#!/usr/bin/env python3
"""Classify vibration time-series into one of five labels.

Stdlib only. Log-space, robust (median) statistics throughout.
"""
import json
import math
import os


def med(a):
    a = sorted(a)
    m = len(a)
    if m == 0:
        return 0.0
    return a[m // 2] if m & 1 else 0.5 * (a[m // 2 - 1] + a[m // 2])


def pct(a, p):
    a = sorted(a)
    return a[min(len(a) - 1, int(p * (len(a) - 1) + 0.5))]


def rolling_median(y, k):
    return [med(y[max(0, j - k):j + k + 1]) for j in range(len(y))]


def binned_medians(y, nb):
    n = len(y)
    nb = min(nb, n)
    bins = [[] for _ in range(nb)]
    for idx in range(n):
        bins[idx * nb // n].append(y[idx])
    return [med(b) for b in bins if b]


def bin_active(tt, yy, nb=120):
    """Downsample the active series to ~nb median points (with median time)."""
    n = len(yy)
    nbin = min(nb, n)
    by, bt = [], []
    for b in range(nbin):
        lo = b * n // nbin
        hi = (b + 1) * n // nbin
        seg = yy[lo:hi]
        bt.append(med(tt[lo:hi]))
        by.append(med(seg))
    return bt, by


def floor_threshold(v, t=None):
    """Log-space threshold below which readings are an inactive floor, or None."""
    y = sorted(math.log(x) for x in v)
    n = len(y)
    if n < 4:
        return None
    j = max(range(n - 1), key=lambda k: y[k + 1] - y[k])
    if y[j + 1] - y[j] < math.log(3.5):
        return None
    thr = 0.5 * (y[j] + y[j + 1])
    is_low = [math.log(x) <= thr for x in v]
    runs = 0
    maxrun = 0
    cr = 0
    for lo in is_low:
        if lo:
            cr += 1
        else:
            if cr:
                runs += 1
                maxrun = max(maxrun, cr)
            cr = 0
    if cr:
        runs += 1
        maxrun = max(maxrun, cr)
    lowfrac = sum(is_low) / n
    # a real floor is a persistent low regime: contiguous runs, not periodic dips
    if runs > 6 and maxrun <= 3 and lowfrac < 0.5:
        return None
    # One long low block is the pre-change level of a step, not inactivity -- but only when the high
    # segment after it is itself a long regime. A short burst at the end of a mostly-inactive record is
    # still a floor, and rule B must see it as one.
    if runs <= 2 and maxrun > 0.2 * n:
        if t is None:
            return None
        hi = [t[i] for i in range(n) if not is_low[i]]
        if hi and hi[-1] - hi[0] >= 14.0:
            return None
    return thr


def active_series(t, v):
    thr = floor_threshold(v, t)
    if thr is None:
        return list(t), [math.log(x) for x in v]
    tt, yy = [], []
    for k in range(len(t)):
        lv = math.log(v[k])
        if lv > thr:
            tt.append(t[k])
            yy.append(lv)
    return tt, yy


def log_band(yy, idx_end):
    """Baseline + noise scale from an early stable slice."""
    n = len(yy)
    q = max(5, min(idx_end, n // 4))
    base = med(yy[:q])
    noise = med([abs(x - base) for x in yy[: max(8, n // 3)]]) * 1.4826 + 1e-6
    return base, noise


def insufficient(tt, yy):
    n = len(yy)
    if n < 15:                                   # rule A
        return True
    if tt[-1] - tt[0] < 14.0:                    # rule B
        return True
    # rule C: clear upward departure only at the very end, 2..5 elevated readings
    base, noise = log_band(yy, n)
    band = base + max(4.0 * noise, 0.20)
    tail = 0
    for x in reversed(yy):
        if x > band:
            tail += 1
        else:
            break
    if 2 <= tail <= 5:
        first_el = n - tail
        # the departure must start from baseline: readings just before are low
        prior = med(yy[max(0, first_el - 6):first_el])
        if prior < band and tt[-1] - 0.5 * (tt[first_el - 1] + tt[first_el]) < 7.0:
            return True
    return False


def two_seg_split(yy):
    """Best single changepoint on ~24 binned medians. Returns (bin_index, nbins, gain)."""
    bm = binned_medians(yy, 24)
    m = len(bm)
    if m < 6:
        return 0, m, 0.0
    base_cost = sum(abs(x - med(bm)) for x in bm)
    best = (0.0, 2)
    for s in range(2, m - 1):
        la, lb = med(bm[:s]), med(bm[s:])
        cost = sum(abs(x - la) for x in bm[:s]) + sum(abs(x - lb) for x in bm[s:])
        gain = base_cost - cost
        if gain > best[0]:
            best = (gain, s)
    return best[1], m, best[0]


def spike_detect(tt, yy):
    """True + onset if a localized multi-reading elevation peaks then recovers."""
    n = len(yy)
    s = sorted(yy)
    j = max(range(len(s) - 1), key=lambda k: s[k + 1] - s[k])
    thr = 0.5 * (s[j] + s[j + 1])
    high = [y for y in yy if y > thr]
    if len(high) < 3:
        return None
    recur = med(high)                       # recurring-spike level (or plateau)
    peak = max(yy)
    if peak - recur < math.log(1.35):
        return None
    # elevated run above (recur * 1.4)
    cut = recur + math.log(1.4)
    best_run = 0
    best_start = 0
    cr = 0
    st = 0
    for k in range(n):
        if yy[k] > cut:
            if cr == 0:
                st = k
            cr += 1
            if cr > best_run:
                best_run = cr
                best_start = st
        else:
            cr = 0
    if best_run < 3:
        return None
    run_end = best_start + best_run - 1
    # a spike clears down toward the earlier level afterwards (real recovery):
    # the tail level comes well below the peak, back near the pre-spike regime.
    if run_end >= n - 2:
        return None
    tail = med(yy[max(run_end + 1, n - max(3, n // 5)):])
    if tail > peak - 0.4 * (peak - recur):
        return None
    return tt[best_start]


def onset_riser(tt, yy):
    """First smoothed reading clearly above the early baseline that holds."""
    n = len(yy)
    base, noise = log_band(yy, n)
    band = base + 1.5 * noise
    bt, by = bin_active(tt, yy, 120)
    m = len(by)
    sm = rolling_median(by, max(1, m // 30))
    for i in range(1, m):
        if sm[i] > band:
            rest = sm[i:]
            frac = sum(1 for x in rest if x > band) / len(rest)
            if frac > 0.75:
                return bt[i]
    return tt[-1]


def is_rise(yy):
    n = len(yy)
    base, noise = log_band(yy, n)
    by = binned_medians(yy, 120)
    m = len(by)
    k = max(2, m // 12)
    sm = rolling_median(by, k)
    q = max(2, m // 8)
    a = med(sm[:q])
    b = med(sm[-q:])
    if b - a < max(math.log(1.5), 6.0 * noise):
        return False
    lastk = max(2, m // 5)
    xs = list(range(m - lastk, m))
    ys = sm[m - lastk:]
    mx = sum(xs) / lastk
    my = sum(ys) / lastk
    end_slope = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / (
        sum((x - mx) ** 2 for x in xs) + 1e-9)
    peak = max(sm)
    peak_late = peak >= a + 0.85 * (b - a)
    return end_slope > 0.3 * noise / lastk and peak_late


def classify(t, v):
    tt, yy = active_series(t, v)
    n = len(yy)
    if n == 0:
        return "insufficient_data", None
    if insufficient(tt, yy):
        return "insufficient_data", None

    sp = spike_detect(tt, yy)
    if sp is not None:
        return "spike_recovery", sp

    if is_rise(yy):
        return "sustained_rise", onset_riser(tt, yy)

    # step: a persistent level shift holding to the end
    s_bin, m, gain = two_seg_split(yy)
    if s_bin > 0:
        bm = binned_medians(yy, 24)
        la, lb = med(bm[:s_bin]), med(bm[s_bin:])
        shift = abs(lb - la)
        # noise after removing the step: MAD of bin deviations within each segment
        flat = med([abs(x - la) for x in bm[:s_bin]] +
                   [abs(x - lb) for x in bm[s_bin:]]) * 1.4826 + 1e-6
        if shift > max(math.log(1.15), 3.0 * flat):
            on = tt[min(int(s_bin * n / m), n - 1)]
            return "step_stable", on

    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        cid = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as f:
            d = json.load(f)
        t, v = d["timestamps"], d["values"]
        try:
            label, onset = classify(t, v)
        except Exception:
            label, onset = "no_change", None
        if onset is not None:
            onset = min(max(float(onset), t[0]), t[-1])
        with open(os.path.join(out_dir, cid + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps({"label": label, "onset_time": onset}) + "\n")


if __name__ == "__main__":
    main()
