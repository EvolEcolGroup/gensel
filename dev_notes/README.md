# gensel developer notes

Notes for developers and Claude sessions. Start with `summary.md` (status)
and `handover.md` (next tasks); `progress.md` is the log, newest first.

## Living documents

- `summary.md`: status and next steps, for Andrea.
- `handover.md`: branches, next tasks and the desktop queue, for the next
  session.
- `progress.md`: log of major activity, newest first.

## Topics

### Memory and speed

- `packed_genotypes.md`: genotypes stored two bits per individual, the
  packed input of the shared kernel (tidygensel's `src/ehh_core.*`), the
  population-ordered rows; design, decisions, checks and numbers.
- `reader_speed.md`: the time spent reading the VCF (half of whole runs on
  real data), the reader's chunks, and speed leads 5 and 10.
