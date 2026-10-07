# fseventsd memory and the memory pressure during the 2026-10-01 re-runs

**Status: solved (2026-10-06).** The owner resolved the memory problem on the machine. The cause of the `fseventsd` growth was not
identified here, and it is not a bug in this repository. Written up so that the next
memory problem on the sweep machine is not misattributed to the sweep. Nothing was changed on the machine.

## Question
During `studies/{n2,fe2s2}_important_reruns.toml` (2026-10-01 03:40 to 11:23) the machine ran short of memory: swap in use
reached 54-62 GB, free swap fell below 1 GB, and macOS killed background daemons. Was the sweep the cause, and what is
`fseventsd`, the largest process on the machine?

## What was run (read-only; the `sudo` commands were run by the user)
`ps`, `top -o mem`, `footprint`, `vm_stat`, `sysctl vm.swapusage`, the Jetsam reports in `/Library/Logs/DiagnosticReports`,
`/usr/bin/log show` for `fseventsd`, `sudo vmmap -summary <pid>`, `sudo fs_usage -w -f filesys -t 30`,
`sudo lsof /dev/fsevents`.

## Result
- **The process.** `fseventsd` (pid 75721, `FSEvents.framework`, version 1413.100.6, macOS 26.5.1 build 25F80) is the macOS
  daemon that records file-system change events for Spotlight, Time Machine, Finder, iCloud/OneDrive and editor file watchers.
  It was launched 2026-08-13 07:17 and had run 49 days.
- **Its memory.** Physical footprint 35.3 GB, and the peak equals the current value. `vmmap`: almost all of it is `MALLOC_SMALL`
  heap, 56.3 GB virtual in 188,203 regions, of which 4.1 GB resident and 30.9 GB swapped out. It is not file mappings. The
  heap has not shrunk in 49 days, which fits a leak or unbounded in-memory bookkeeping inside the daemon.
- **It did not grow during the sweep.** The Jetsam reports (10 events, all 2026-10-01, 03:57:47 to 09:08:17) list `fseventsd` as
  the largest process each time, at 37.7 GB resident at 03:57 and 37.8 GB at 09:08. Before 03:57 no Jetsam report exists, so its
  size earlier that day is not known.
- **What the system killed.** Background daemons were jettisoned over and over (`geod`, `secinitd`, `trustd`,
  `historicalaudiod`, `mdworker_shared`, `replayd`, `cfprefsd`, `assessmentagent`, ...). No Python process of the sweep was
  jettisoned, and no sweep call failed (every call exited 0).
- **What the sweep used.** `ps` RSS undercounts: it leaves out compressed and swapped pages. The Jetsam snapshots count the
  Python processes at 6.1 GB (03:57, warm-up) and about 22 GB (36-37 processes, 08:31-09:08, post-processing). That counts
  compressed pages and probably overstates the true footprint. Per process: 400-600 MB during sampling (`top`), 2.0-2.5 GB
  for rotation workers in the 09:08 snapshot. The machine has 24 GB of RAM.
- **Client activity.** About 120 bursts an hour of `fseventsd` resolving user groups, spaced 35-39 s apart: one client
  connects about every 36 s.
- **File activity over 30 s** (`fs_usage`, the pipeline's own `awk` and the swap-paging `kernel_task` lines removed): `Helper`
  (app unknown, name truncated) 7,367 operations, `replayd` 4,761, `codex` about 2,777 in two processes,
  `spotlightknowledged.updater` 1,317, `fseventsd` itself 511. These are system calls, not FSEvents events, so they do not
  establish which client feeds the daemon.
- **Dead ends.** `sudo lsof /dev/fsevents` printed nothing. `.fseventsd` holds about 5,450 entries and is not readable
  without root. Time Machine `backupd` reports "Failed to mount destination"; whether that matters is not shown.
- **Outside sources.** General reports tie `fseventsd` leaks to heavy file churn (for example a writable home directory
  in a container tool, [colima#1569](https://github.com/abiosoft/colima/issues/1569)); the usual workaround is restarting the
  daemon. Nothing found is specific to build 25F80.

## Interpretation
The memory shortage was a standing condition (a ~35 GB `fseventsd` heap, 31 GB of it in swap) that the sweep, with 15
single-threaded workers and rotation workers of 2 GB each, tipped over. The sweep did not cause the growth. The
cause of the growth in `fseventsd` and the client that feeds it are not identified.

## Decision
No action was taken on the machine. Recommended, for the owner to run:
1. `sudo killall fseventsd` (launchd restarts it at normal size; Spotlight and editor watchers briefly lose their event history).
2. Check for regrowth: `sudo vmmap -summary $(pgrep fseventsd) | grep 'Physical footprint:'`. If it climbs to GBs within days,
   quit the apps behind `Helper`, `replayd` and `codex` one at a time and recheck.
3. Reboot when convenient. File Apple Feedback with the `vmmap` summary if it regrows quickly.

For the sweeps: before a long run, check `sysctl vm.swapusage` and the `fseventsd` footprint
(`top -l 1 -o mem -stats pid,mem,cmprs,command -n 3`). If free memory is short, lower `max_concurrent` or `jobs` in
`[experiment.resources]` (the defaults are 3 concurrent calls and 5 jobs on 15 cores).

## Reproduce
    top -l 1 -o mem -stats pid,mem,cmprs,command -n 5
    sysctl vm.swapusage
    sudo vmmap -summary $(pgrep fseventsd) | head -40
    sudo fs_usage -w -f filesys -t 30 | awk '{print $NF}' | sort | uniq -c | sort -rn | head
    ls /Library/Logs/DiagnosticReports | grep Jetsam     # per-process resident pages at each memory-pressure kill
