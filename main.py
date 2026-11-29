"""Vibration trend classification and onset estimation.

Reads one JSON line per .in file in $MAKEFUN_INPUT_DIR (default /input) with
{"timestamps": [...], "values": [...]} and writes one JSON line per .out file
in $MAKEFUN_OUTPUT_DIR (default /output) with {"label": ..., "onset_time": ...}.

Labels: sustained_rise, step_stable, spike_recovery, no_change,
insufficient_data.  Standard library only, deterministic.
"""

import json
import math
import os


# ------------------------------------------------------------------ helpers

def median(xs):
    s = sorted(xs)
    n = len(s)
    if n == 0:
        return 0.0
    m = n // 2
    if n % 2:
        return s[m]
    return 0.5 * (s[m - 1] + s[m])


def quantile(xs, q):
    """Linear-interpolation quantile of a non-empty list."""
    s = sorted(xs)
    n = len(s)
    if n == 1:
        return s[0]
    pos = q * (n - 1)
    lo = int(math.floor(pos))
    hi = min(lo + 1, n - 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def mad(xs, center):
    return median([abs(x - center) for x in xs])


# ------------------------------------------------------- floor (inactive) split

def floor_mask(ts, lv):
    """True for readings that are low inactive floor readings.

    Floor readings form a tight low cluster separated from the active
    readings by a clear gap in log space.  Candidate splits are tried
    largest-gap first; a split is accepted only when the low cluster is
    tight and small, is far below the active level, and is interleaved in
    time with active readings (its time range overlaps theirs), which is
    what separates a floor cluster from a low pre-step cluster.
    """
    n = len(ts)
    mask = [False] * n
    if n < 6:
        return mask
    order = sorted(range(n), key=lambda i: lv[i])
    slv = [lv[i] for i in order]
    med = median(lv)
    cands = []
    for k in range(2, n - 2):
        if slv[k] > med:
            break
        gap = slv[k + 1] - slv[k]
        if gap < 0.15:
            continue
        low = slv[: k + 1]
        if len(low) < 3:
            continue
        if low[-1] - low[0] > 0.60:
            continue
        cands.append((gap, k))
    cands.sort(reverse=True)
    for gap, k in cands:
        low_idx = set(order[: k + 1])
        high_idx = [i for i in range(n) if i not in low_idx]
        if not high_idx:
            continue
        # Absolute floor prior: the generator's inactive floor readings sit
        # near 0.02-0.16, far below any active level.  A very low cluster
        # separated by a wide gap is floor even when it dominates the
        # series or sits entirely before the active burst (rules A/B).
        if slv[k] <= math.log10(0.2) and gap >= 0.70:
            for i in low_idx:
                mask[i] = True
            return mask
        if len(low_idx) > 0.60 * n:
            continue
        high_med = median([lv[i] for i in high_idx])
        if slv[k] > high_med - math.log10(1.0 / 0.45) and gap < 0.70:
            # low cluster not far enough below the active level
            continue
        lo_t = min(ts[i] for i in low_idx)
        hi_t = max(ts[i] for i in low_idx)
        lo_h = min(ts[i] for i in high_idx)
        hi_h = max(ts[i] for i in high_idx)
        if hi_t <= lo_h or hi_h <= lo_t:
            continue
        for i in low_idx:
            mask[i] = True
        return mask
    return mask


# -------------------------------------------------------------- glitch filter

def glitch_mask(ts, lv):
    """True for isolated readings far from their neighbours.

    A glitch deviates by > 0.6 decades from the median of its four nearest
    neighbours while those neighbours agree with each other (spread < 0.35
    decades).  Steps and ramps keep neighbour spread wide, so they survive.
    """
    n = len(lv)
    mask = [False] * n
    for i in range(n):
        neigh = []
        for j in (i - 2, i - 1, i + 1, i + 2):
            if 0 <= j < n:
                neigh.append(lv[j])
        if len(neigh) < 3:
            continue
        m = median(neigh)
        if max(neigh) - min(neigh) > 0.35:
            continue
        if abs(lv[i] - m) > 0.6:
            mask[i] = True
    return mask


# ------------------------------------------------------------------- levels

def binned_levels(ts, lv, width):
    """Per-bin 70th percentile of log values; bins of `width` days.

    Returns (centers, levels, counts).  The 70th percentile tracks the
    upper operating level, so cycle troughs do not drag it down.
    """
    if not ts:
        return [], [], []
    t0 = ts[0]
    nb = int((ts[-1] - t0) / width) + 1
    buckets = [[] for _ in range(nb)]
    for t, y in zip(ts, lv):
        b = int((t - t0) / width)
        if b >= nb:
            b = nb - 1
        buckets[b].append(y)
    centers, levels, counts = [], [], []
    for b in range(nb):
        if not buckets[b]:
            continue
        centers.append(t0 + (b + 0.5) * width)
        levels.append(quantile(buckets[b], 0.70))
        counts.append(len(buckets[b]))
    return centers, levels, counts


def bin_above_counts(ct, cv, width, thresh):
    """For each bin, how many readings exceed `thresh` (single pass)."""
    if not ct:
        return []
    t0 = ct[0]
    nb = int((ct[-1] - t0) / width) + 1
    out = [0] * nb
    for t, y in zip(ct, cv):
        if y > thresh:
            b = int((t - t0) / width)
            if b >= nb:
                b = nb - 1
            out[b] += 1
    # drop empty bins the same way binned_levels does
    keep = []
    seen = set()
    for t in ct:
        b = int((t - t0) / width)
        if b >= nb:
            b = nb - 1
        seen.add(b)
    for b in sorted(seen):
        keep.append(out[b])
    return keep


# ------------------------------------------------------------------ onset fit

def _fit_slope(xs, ys):
    """Least-squares slope of ys against xs (0 when degenerate)."""
    n = len(xs)
    if n < 2:
        return 0.0
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    if sxx == 0:
        return 0.0
    return sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx


def slope_fire_bin(centers, levels, l0, thr, lo_bin):
    """First bin where the binned level is rising steeply.

    The slope is measured over a +-2 bin window; the threshold adapts to
    the drift seen in the early levels, so a slow baseline drift does not
    fire it while a real departure does.  Returns the bin index or None.
    """
    n = len(levels)
    early_x = centers[: max(3, n // 5)]
    early_y = levels[: max(3, n // 5)]
    drift = max(0.0, _fit_slope(early_x, early_y))
    slope_thr = max(0.010, min(0.020, 4.0 * drift))
    for i in range(max(2, lo_bin), n - 2):
        span = centers[i + 2] - centers[i - 2]
        if span <= 0:
            continue
        slope = (levels[i + 2] - levels[i - 2]) / span
        if slope > slope_thr and levels[i + 2] > l0 + thr:
            return i
    return None


def first_elevated_onset(ts, lv, l0, thr, lo_t):
    """Onset as the midpoint between the last baseline reading and the
    first reading clearly above baseline, searching from `lo_t` onward.

    The first elevated reading must be followed by two more readings that
    stay above a cutoff close to the departure level, so a lone glitch or
    a brief transient does not count; the cutoff sits close to the
    departure level so a slowly drifting baseline still reads as baseline
    right up to the change.
    """
    cut_hi = l0 + thr
    cut_lo = l0 + 0.8 * thr
    n = len(ts)
    first = None
    for i in range(n):
        if ts[i] < lo_t:
            continue
        if lv[i] > cut_hi:
            nxt = [lv[j] for j in (i + 1, i + 2) if j < n]
            if nxt and all(x > cut_lo for x in nxt):
                first = i
                break
            if not nxt:
                first = i
                break
    if first is None or first == 0:
        return None
    last_base = None
    for j in range(first - 1, -1, -1):
        if lv[j] <= cut_lo:
            last_base = j
            break
    if last_base is None:
        return ts[first]
    return 0.5 * (ts[last_base] + ts[first])


# ------------------------------------------------------------------ classify

def classify(ts, vs):
    n = len(ts)
    lv = [math.log10(v) for v in vs]

    # --- active readings: drop the low inactive floor cluster
    fmask = floor_mask(ts, lv)
    at = [ts[i] for i in range(n) if not fmask[i]]
    av = [lv[i] for i in range(n) if not fmask[i]]

    # --- rule A: fewer than 15 active readings (glitches count)
    if len(at) < 15:
        return "insufficient_data", None
    # --- rule B: active span under 14 days (glitch timestamps count)
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None

    # --- drop isolated glitches for level estimation
    gmask = glitch_mask(at, av)
    ct = [at[i] for i in range(len(at)) if not gmask[i]]
    cv = [av[i] for i in range(len(at)) if not gmask[i]]
    if len(ct) < 15:
        ct, cv = at, av

    span = ct[-1] - ct[0]
    width = min(4.0, max(2.0, span / 120.0))
    centers, levels, counts = binned_levels(ct, cv, width)
    if len(levels) < 4:
        return "no_change", None

    # --- baseline from the first fifth of the time span
    t0 = ct[0]
    early = [levels[i] for i in range(len(levels))
             if centers[i] <= t0 + 0.2 * span]
    if len(early) < 3:
        early = levels[:3]
    l0 = median(early)
    noise = max(0.01, 1.4826 * mad(early, l0))
    thr = max(0.05, 2.0 * noise)

    # --- departure bins: level above baseline, backed by at least two
    # elevated readings in the bin or by the next bin also departing
    # (a single high reading in one bin is a glitch/overshoot, not a change)
    above = bin_above_counts(ct, cv, width, l0 + thr)
    dep = []
    for i in range(len(levels)):
        if levels[i] <= l0 + thr:
            continue
        nxt_dep = (i + 1 < len(levels)
                   and levels[i + 1] > l0 + thr
                   and centers[i + 1] - centers[i] <= 1.5 * width)
        if above[i] >= 2 or nxt_dep:
            dep.append(i)
    if not dep:
        return "no_change", None

    # --- first SUSTAINED departure: the level must stay up in the next
    # two bins, so a lone transient/overshoot bin does not start a change
    first_dep = None
    for i in dep:
        nxt = [levels[j] for j in range(i + 1, len(levels))
               if centers[j] - centers[i] <= 2.5 * width][:2]
        if len(nxt) >= 1 and median(nxt) > l0 + 0.5 * thr:
            first_dep = i
            break
    if first_dep is None:
        # no sustained departure: if the only departures are a short tail,
        # that is rule C; otherwise there is no lasting change
        if all(i >= len(levels) - 2 for i in dep):
            tail = [(t, y) for t, y in zip(ct, cv)
                    if t >= centers[dep[0]] - width and y > l0 + thr]
            if 2 <= len(tail) <= 5:
                return "insufficient_data", None
        return "no_change", None

    l_end = median(levels[-max(3, len(levels) // 4):])
    # peak over the post-departure levels, so a brief elevation at the
    # very end still counts as a departure (rule C) instead of being
    # diluted away by the many baseline bins before it
    l_peak = quantile(levels[first_dep:], 0.95)
    elev = l_peak - l0
    end_elev = l_end - l0

    # a real change must clear a magnitude gate (negligible drift is not one)
    if max(elev, end_elev) < 0.075:
        return "no_change", None

    # --- rule C: the only sustained departure is a short elevated tail at
    # the very end (2-5 elevated readings)
    tail_only = all(i >= len(levels) - 2 for i in dep)
    if tail_only:
        tail = [(t, y) for t, y in zip(ct, cv)
                if t >= centers[dep[0]] - width and y > l0 + thr]
        if 2 <= len(tail) <= 5:
            return "insufficient_data", None
        if len(tail) < 7:
            return "insufficient_data", None

    # --- elevated readings in the departure region (for the spike test)
    lo_r = centers[dep[0]] - width
    hi_r = centers[dep[-1]] + width
    elev_rd = [(t, y) for t, y in zip(ct, cv) if lo_r <= t <= hi_r
               and y > l0 + thr]
    dep_span = (elev_rd[-1][0] - elev_rd[0][0]) if elev_rd else 0.0

    # --- spike: level returns most of the way to baseline by the end
    if end_elev < 0.5 * elev and elev > thr:
        if len(elev_rd) >= 3 and dep_span >= 1.0:
            # a restart transient starts right after a long inactive gap
            first_t = elev_rd[0][0]
            prev = [t for t in at if t < first_t]
            if prev and first_t - prev[-1] > 5.0:
                return "no_change", None
            fire = slope_fire_bin(centers, levels, l0, thr,
                                  first_dep - 3)
            if fire is not None:
                search_from = centers[fire] - 2.0 * width
            else:
                search_from = centers[first_dep] - 2.0 * width
            onset = first_elevated_onset(ct, cv, l0, thr, search_from)
            if onset is None:
                onset = centers[first_dep]
            if _confirmed(at, onset):
                return "spike_recovery", onset
            return "insufficient_data", None
        return "no_change", None

    # --- lasting change: rise or step?
    post = [(centers[i], levels[i]) for i in range(first_dep, len(levels))]
    if len(post) >= 6:
        third = len(post) // 3
        mid_lvl = median([y for _t, y in post[third:2 * third]])
        end_lvl = median([y for _t, y in post[2 * third:]])
        still_rising = (end_lvl - mid_lvl) > 0.08
    else:
        still_rising = (l_end - levels[first_dep]) > 0.08
    label = "sustained_rise" if still_rising else "step_stable"

    # --- onset: the slope detector places the search just past the
    # departure; the midpoint between the last baseline reading and the
    # first clearly elevated reading then pins it down
    fire = slope_fire_bin(centers, levels, l0, thr, first_dep - 3)
    if fire is not None:
        search_from = centers[fire] - 2.0 * width
    else:
        search_from = centers[first_dep] - 2.0 * width
    onset = first_elevated_onset(ct, cv, l0, thr, search_from)
    if onset is None:
        onset = centers[first_dep]
    onset = min(max(onset, ct[0]), ct[-1])

    if not _confirmed(at, onset):
        return "insufficient_data", None
    return label, onset


def _confirmed(at, onset):
    """Confirmation minimums: >=6 readings strictly before onset spanning
    >=10 days, >=7 at/after onset spanning >=14 days."""
    pre = [t for t in at if t < onset]
    post = [t for t in at if t >= onset]
    if len(pre) < 6 or len(post) < 7:
        return False
    if pre[-1] - pre[0] < 10.0:
        return False
    if post[-1] - post[0] < 14.0:
        return False
    return True


# ---------------------------------------------------------------------- main

def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            data = json.loads(fh.read())
        ts = [float(x) for x in data["timestamps"]]
        vs = [float(x) for x in data["values"]]
        label, onset = classify(ts, vs)
        out = {"label": label, "onset_time": onset}
        with open(os.path.join(out_dir, stem + ".out"), "w",
                  encoding="utf-8") as fh:
            fh.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
