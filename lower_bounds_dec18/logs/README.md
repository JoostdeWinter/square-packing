# Reading the replay records

* `charges.json` lists all line checks. The field `digest` is the line file hash. `kind` distinguishes the primary traversal from the second implementation. `sanitize` marks runs with the undefined-behavior sanitizer.
* `replay.json.gz` contains 645 separate full area replays with the release checker. The tuples are [angle root, nodes visited, terminal leaves, least certified mass in units of 2⁻⁴⁸, changes of angular interval, maximum depth]. `diffs` records any mismatching root summaries against the search runs, excluding the separate clip counter.
* `search.json.gz` contains the accepted search run for each area input, keyed by the proof ID. Each tuple contains [angle root, depth limit, nodes visited, terminal leaves, clips, maximum depth, least certified mass in units of 2⁻⁴⁸, changes of angular interval].
* `cpu` and `search_cpu_s` record seconds of CPU time in the local environment. A replay time includes input reconstruction and checking. The line timers start after compilation. Each logged check is complete for its individual input. The geometry is recomputed on request.

The logs and the archive of superseded witnesses are optional for review of the selected results.
