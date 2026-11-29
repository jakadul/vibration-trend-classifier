# Brief: vibration trend classification

You are writing a Python 3.13 program, `main.py`, at the root of this repository. Standard library only, no
third-party packages. Nothing may be installed before it runs.

## Input and output

For each `<id>.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) write `<id>.out` into `$MAKEFUN_OUTPUT_DIR`
(default `/output`), creating the directory if it does not exist.

The input file holds one UTF-8 JSON line with two keys, `timestamps` and `values`: equal-length arrays of 4
to 30000 elements. Timestamps are finite, strictly increasing elapsed days in [0, 3650]. Values are finite
positive amplitudes at most 1,000,000.

The output is one UTF-8 JSON line with exactly two keys, `label` and `onset_time`. For a change, `onset_time`
is a finite number inside the inclusive input time range. Otherwise it is `null`.

Each case must finish in 1.2 seconds.

## Labels

- `sustained_rise` — the baseline keeps rising through the end. It may rise linearly, accelerate, rise in two
  stages, or slow and still rise.
- `step_stable` — the baseline moves to a persistent higher plateau, abruptly, across an inactive period, or
  along a finite ramp. A brief overshoot is possible. The onset is when the transition begins.
- `spike_recovery` — a genuine multi-reading, multi-day elevation peaks and then recovers fully or mostly
  toward the earlier baseline.
- `no_change` — the baseline stays essentially unchanged, including negligible drift. Temporary effects alone
  do not count as changes.
- `insufficient_data` — see the three rules below.

## Rules for insufficient_data

A. Fewer than 15 active readings. Exclude low inactive readings; count glitches during active periods.
B. The last active time minus the first active time is less than 14 days. Keep active glitches as timestamps.
   Either A or B takes precedence regardless of shape.
C. A and B do not apply, and a clear upward departure only at the very end has 2 to 5 elevated active readings
   after excluding glitches. The last active timestamp minus the midpoint between the last pre-departure
   active timestamp and the first elevated tail timestamp is less than 7 days. Use the full active timestamps
   before removing glitches for both time calculations. A restart transient, a return to an earlier high
   regime, or a lone glitch does not trigger C. Classify any earlier confirmed change as such. Sparse or
   noisy but judgeable series do not qualify by default.

## Confirmation requirements

A confirmed change requires at least 15 active readings spanning at least 14 days overall, at least 6 strictly
before true onset spanning at least 10 days, and at least 7 at or after onset spanning at least 14 days. A
spike must show elevation and recovery in the post-onset group. Exclude ambiguous cases between C and
confirmation, with 6 post-onset readings or spans from 7 to under 14 days.

## Temporary effects

Sampling can be uneven, vary in density, or leave gaps of days to weeks. Inactive periods may log low floor
readings or no readings. Restart transients raise values briefly before decaying. A persistently higher
baseline after restart can be a step after allowing for regime changes. Recurring operational glitches appear
as isolated spikes inside otherwise steady stretches and must not be read as the change.

## Scoring

A hidden checker compares your `label` with the reference label. When the reference names a change,
`onset_time` must also fall within 4 days of the closed interval between the adjacent readings bracketing the
reference onset. Score is the number of hidden tests passed; partial credit counts. There are 10 hidden tests.

## Work available for local checking

`../kit/*/examples/input/dev-1.in` .. `dev-8.in` are eight public examples, and `../kit/*/examples/reference/`
holds each one's reference answer plus `checker/main.ts`, the official checker. Run the checker as:

    node ../kit/*/examples/reference/checker/main.ts <input> <expected> <your output>

Exit 0 means accepted. Aim for 8 of 8 accepted. Also make the program handle 30,000-point inputs within the
1.2 second cap.
