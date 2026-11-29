"""Vibration trend classification and onset estimation.

Reads an irregularly sampled vibration series (timestamps in elapsed days,
values as positive amplitudes) and classifies its underlying trend:
sustained_rise, step_stable, spike_recovery, no_change, or
insufficient_data. For a change, onset_time estimates when the baseline
first departed.

Method (all work in log10 amplitude, where multiplicative changes are
additive):
  * Split readings into active vs inactive-floor by the largest log gap.
  * Isolated floor readings inside active stretches count as glitches.
  * Rules A/B (too few active readings / too short an active span) give
    insufficient_data.
  * A spike is a mid-series peak that recovers toward the baseline.
  * A lasting change is found from the end-minus-baseline shift; its
    onset comes from a fraction-of-change crossing, refined by a tangent
    extrapolation for rises and a midpoint crossing for steps.
  * A clear upward departure only at the very end (rule C) is
    insufficient_data, not a change.
"""

import bisect
import json
import math
import os
import statistics

LABELS = (
    "sustained_rise",
    "step_stable",
    "spike_recovery",
    "no_change",
    "insufficient_data",
)


def med(xs):
    return statistics.median(xs)


def pct(xs, q):
    """q-th quantile (0..1) by nearest rank, matching the tested prototype."""
    s = sorted(xs)
    if not s:
        return 0.0
    i = min(len(s) - 1, max(0, int(q * len(s))))
    return s[i]


def mad(xs):
    m = med(xs)
    return med([abs(x - m) for x in xs])


def run3(y, i, thr):
    """True when y[i], y[i+1], y[i+2] are all above thr."""
    return y[i] > thr and y[i + 1] > thr and y[i + 2] > thr


def floor_threshold(values):
    """Amplitude below which a reading is an inactive floor reading.

    Uses the largest log10 gap (at least 0.3 decades) among gaps whose
    lower side holds under 70% of the readings, accepting the first gap
    (largest first) whose low cluster tops out below 0.2. Falls back to
    an absolute threshold of 0.2.
    """
    logs = sorted(math.log10(v) for v in values)
    n = len(logs)
    gaps = []
    for i in range(n - 1):
        g = logs[i + 1] - logs[i]
        if g >= 0.3 and i < int(0.7 * n):
            gaps.append((g, i))
    gaps.sort(reverse=True)
    for g, i in gaps:
        if logs[i] < math.log10(0.2):
            return 10.0 ** ((logs[i] + logs[i + 1]) / 2.0)
    return 0.2


def split_active(timestamps, values):
    """Return (A, C): A = value-active readings, C = A plus glitches.

    A reading is value-active when its value is at or above the floor
    threshold. A floor reading counts as a glitch (kept in C only, for
    counts and spans) when it is isolated -- no other floor reading
    within 7 days -- and at least 4 active readings lie within 7 days.
    Each list holds (time, value) pairs sorted by time.
    """
    thr = floor_threshold(values)
    n = len(values)
    is_active = [values[i] >= thr for i in range(n)]
    # Prefix sums so a +-7 day window count is O(1) after a bisect.
    pref_act = [0] * (n + 1)
    for i in range(n):
        pref_act[i + 1] = pref_act[i] + (1 if is_active[i] else 0)
    A = [(timestamps[i], values[i]) for i in range(n) if is_active[i]]
    C = list(A)
    for i in range(n):
        if is_active[i]:
            continue
        t = timestamps[i]
        lo = bisect.bisect_left(timestamps, t - 7.0)
        hi = bisect.bisect_right(timestamps, t + 7.0)
        n_act = pref_act[hi] - pref_act[lo]
        n_floor = (hi - lo) - n_act  # includes this reading itself
        if n_floor - 1 == 0 and n_act >= 4:
            C.append((timestamps[i], values[i]))
    C.sort(key=lambda p: p[0])
    return A, C


def classify(timestamps, values):
    """Classify one series. Returns (label, onset_time_or_None)."""
    A, C = split_active(timestamps, values)
    mC = len(C)
    m = len(A)
    if mC < 15:
        return "insufficient_data", None
    if mC >= 2 and (C[-1][0] - C[0][0]) < 14.0:
        return "insufficient_data", None
    if m < 10:
        return "insufficient_data", None

    ta = [a[0] for a in A]
    y = [math.log10(a[1]) for a in A]
    t0, t1 = ta[0], ta[-1]
    span = t1 - t0

    diffs = [y[i + 1] - y[i] for i in range(m - 1)]
    sigma = 1.4826 * mad(diffs) / math.sqrt(2.0) if diffs else 0.0
    if sigma != sigma:  # NaN guard
        sigma = 0.0
    D = max(0.055, 2.5 * sigma)

    # Rolling-median profile (+-5 days, at least 3 readings). Windows are
    # found by bisect, so this stays fast on long series.
    s = []
    for i in range(m):
        lo = bisect.bisect_left(ta, ta[i] - 5.0)
        hi = bisect.bisect_right(ta, ta[i] + 5.0)
        if hi - lo >= 3:
            w = y[lo:hi]
        else:
            # Sparse region: the 3 nearest readings by time are the
            # adjacent indices (timestamps are sorted).
            w = y[max(0, i - 1):min(m, i + 2)]
        s.append(med(w))
    # Baseline B from the first quarter of the span (not the first half:
    # a change sitting early in the series would otherwise contaminate
    # the baseline with post-change readings). End level E from the
    # last 20% of the span.
    quarter = t0 + 0.25 * span
    B = med([s[i] for i in range(m) if ta[i] <= quarter])
    E = med([s[i] for i in range(m) if ta[i] >= t1 - 0.2 * span])

    # Highest 3-day forward median (the peak of any temporary elevation).
    peak = -1e18
    peak_i = -1
    for i in range(m):
        hi = bisect.bisect_right(ta, ta[i] + 3.0)
        w = y[i:hi]
        if len(w) >= 2:
            mm = med(w)
            if mm > peak:
                peak = mm
                peak_i = i

    def confirm_counts(onset):
        pre = [j for j in range(mC) if C[j][0] < onset]
        post = [j for j in range(mC) if C[j][0] >= onset]
        pre_span = (C[pre[-1]][0] - C[pre[0]][0]) if len(pre) >= 2 else 0.0
        post_span = (C[post[-1]][0] - C[post[0]][0]) if len(post) >= 2 else 0.0
        return pre, post, pre_span, post_span

    # ---- spike check first (peak mid-series, with recovery after) ----
    if (
        peak_i >= 0
        and ta[peak_i] < t1 - 14.0
        and peak - E > max(0.15, 3.0 * sigma)
        and peak - B > D
    ):
        mid = (B + peak) / 2.0
        onset = None
        oi = None
        for i in range(max(0, peak_i - 30), m - 2):
            if run3(y, i, mid):
                cnt_thr = B + 0.35 * (peak - B)
                hi = bisect.bisect_right(ta, ta[i] + 7.0)
                cnt = sum(1 for j in range(i, hi) if y[j] > cnt_thr)
                if cnt >= 4:
                    onset = ta[i]
                    oi = i
                    break
        if onset is not None:
            pre, post, pre_span, post_span = confirm_counts(onset)
            rec_ok = (E - B) < max(0.12, 2.5 * sigma) and (E - B) < 0.4 * (peak - B)
            if (
                len(pre) >= 6 and pre_span >= 10.0
                and len(post) >= 7 and post_span >= 14.0
                and rec_ok
            ):
                gap_before = (onset - ta[oi - 1]) if oi > 0 else 0.0
                if gap_before > 10.0:
                    # Restart transient guard: elevation that decays back
                    # within 5 days of a restart is not a spike.
                    back = None
                    for j in range(oi, m):
                        if s[j] < B + 0.5 * (peak - B):
                            back = ta[j]
                            break
                    if back is not None and back - onset < 5.0:
                        pass
                    else:
                        return "spike_recovery", onset
                else:
                    return "spike_recovery", onset

    # ---- lasting change (rise or step) ----
    if E - B >= D:
        best = None
        # On long series, evaluate splits on a coarse grid (at most ~2000
        # candidates); the onset is refined afterwards, so a grid spacing
        # of a few days is plenty. Short series evaluate every split.
        stride = max(1, m // 2000)
        for k in range(0, m, stride):
            lo_pre = bisect.bisect_left(ta, ta[k] - 21.0)
            hi_post = bisect.bisect_right(ta, ta[k] + 21.0)
            pre_w = y[lo_pre:k]
            post_w = y[k + 1:hi_post]
            if len(pre_w) >= 4 and len(post_w) >= 4:
                sh = med(post_w) - med(pre_w)
                if best is None or sh > best[0]:
                    best = (sh, k)
        if best is not None and best[0] >= D:
            sh, k = best
            tk = ta[k]
            mid = (B + E) / 2.0
            onset_mid = None
            for i in range(max(0, k - 40), m - 2):
                if ta[i] < tk - 21.0:
                    continue
                if run3(y, i, mid):
                    onset_mid = ta[i]
                    break
            if onset_mid is None:
                onset_mid = tk
            # Fraction-method onset: first run of 3 above a low fraction
            # of the total change, with a no-decay check on the next
            # five readings.
            onset_est = None
            thr2 = B + max(0.12 * (E - B), 1.5 * sigma)
            for i in range(m - 2):
                if ta[i] < t0 + 10.0 or ta[i] > onset_mid:
                    continue
                if run3(y, i, thr2):
                    nxt = y[i + 3:i + 8]
                    if len(nxt) >= 3 and med(nxt) >= med(y[i:i + 3]) - 2.0 * sigma:
                        onset_est = ta[i]
                        break
            if onset_est is None:
                onset_est = onset_mid
            # Rise vs step: level in the last third vs the first third
            # after the estimated onset.
            third = (t1 - onset_est) / 3.0
            lv_first = [y[j] for j in range(m) if onset_est <= ta[j] < onset_est + third]
            lv_last = [y[j] for j in range(m) if ta[j] >= onset_est + 2.0 * third]
            n_third = max(1, min(len(lv_first), len(lv_last)))
            d_thirds = (med(lv_last) - med(lv_first)) if lv_first and lv_last else 0.0
            rise_thr = max(0.08, 4.0 * 1.25 * sigma / math.sqrt(n_third)) if sigma > 0 else 0.08
            is_rise = d_thirds > rise_thr
            # Candidate onset refined by type.
            if is_rise:
                # Tangent extrapolation: robust slope from the medians of
                # the first and last thirds of the early established rise
                # (end burst excluded), extrapolated back to baseline.
                cand = None
                w = [
                    (ta[q], y[q]) for q in range(m)
                    if onset_est <= ta[q] <= onset_est + 15.0 and ta[q] <= t1 - 2.0
                ]
                if len(w) >= 6:
                    t_lo = onset_est
                    t_hi = min(onset_est + 15.0, t1 - 2.0)
                    mid_t = (t_lo + t_hi) / 2.0
                    first = [p for p in w if p[0] <= mid_t]
                    last = [p for p in w if p[0] > mid_t]
                    if len(first) >= 2 and len(last) >= 2:
                        lv1 = med([p[1] for p in first])
                        lv2 = med([p[1] for p in last])
                        t1m = med([p[0] for p in first])
                        t2m = med([p[0] for p in last])
                        if t2m > t1m and lv2 > lv1:
                            slope = (lv2 - lv1) / (t2m - t1m)
                            t_ext = t1m - (lv1 - B) / slope
                            if t0 + 10.0 <= t_ext <= onset_est:
                                cand = t_ext
                if cand is None:
                    cand = onset_est
            else:
                post_w0 = [y[j] for j in range(m) if onset_est <= ta[j] <= onset_est + 21.0]
                post_level = med(post_w0) if post_w0 else E
                mid2 = (B + post_level) / 2.0
                cand = None
                for i in range(m - 2):
                    if ta[i] < onset_est - 10.0:
                        continue
                    if run3(y, i, mid2):
                        nxt = y[i + 3:i + 8]
                        if len(nxt) >= 3 and med(nxt) >= med(y[i:i + 3]) - 2.0 * sigma:
                            cand = ta[i]
                            break
                if cand is None:
                    cand = onset_est
            # Try candidates in order (refined first, then fraction onset).
            cands = []
            for c in (cand, onset_est):
                if c is not None and c not in cands:
                    cands.append(c)
            for cand in cands:
                pre_w = [y[j] for j in range(m) if cand - 21.0 <= ta[j] < cand]
                post_w = [y[j] for j in range(m) if cand <= ta[j] <= cand + 21.0]
                sep_ok = True
                if len(pre_w) >= 4 and len(post_w) >= 4:
                    sep_ok = pct(post_w, 0.10) > pct(pre_w, 0.75)
                pre, post, pre_span, post_span = confirm_counts(cand)
                if (
                    len(pre) >= 6 and pre_span >= 10.0
                    and len(post) >= 7 and post_span >= 14.0
                    and sep_ok
                ):
                    return ("sustained_rise" if is_rise else "step_stable"), cand
            cand = cands[-1]
            pre, post, pre_span, post_span = confirm_counts(cand)
            if len(post) <= 5 and post_span < 7.0:
                return "insufficient_data", None
            if len(pre) < 6 or pre_span < 10.0:
                return "no_change", None
            return "insufficient_data", None

    # ---- rule C: clear upward departure only at the very end ----
    tail_thr = B + max(0.12, 2.5 * sigma)
    for kk in range(2, 6):
        if m < kk + 1:
            break
        tail = y[m - kk:]
        if med(tail) > tail_thr:
            t_first_tail = ta[m - kk]
            t_last_pre = ta[m - kk - 1]
            midpt = (t_last_pre + t_first_tail) / 2.0
            if t1 - midpt < 7.0 and (t_first_tail - t_last_pre) <= 7.0:
                return "insufficient_data", None
    return "no_change", None


def process_case(data):
    """Classify one parsed input object; always returns a valid answer."""
    try:
        ts = data["timestamps"]
        vs = data["values"]
        if not isinstance(ts, list) or not isinstance(vs, list):
            raise ValueError("timestamps/values must be arrays")
        if len(ts) != len(vs) or len(ts) < 4:
            raise ValueError("bad lengths")
        ts = [float(x) for x in ts]
        vs = [float(x) for x in vs]
        if any(not math.isfinite(x) for x in ts + vs):
            raise ValueError("non-finite value")
        if any(vs[i] <= 0 for i in range(len(vs))):
            raise ValueError("non-positive value")
        if any(ts[i + 1] <= ts[i] for i in range(len(ts) - 1)):
            raise ValueError("timestamps not strictly increasing")
        label, onset = classify(ts, vs)
    except Exception:
        label, onset = "insufficient_data", None
    if label not in LABELS:
        label, onset = "insufficient_data", None
    if label in ("sustained_rise", "step_stable", "spike_recovery"):
        if onset is None or not math.isfinite(onset):
            label, onset = "insufficient_data", None
        else:
            onset = round(float(onset), 6)
    else:
        onset = None
    return {"label": label, "onset_time": onset}


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        stem = name[:-3]
        in_path = os.path.join(in_dir, name)
        out_path = os.path.join(out_dir, stem + ".out")
        try:
            with open(in_path, "r", encoding="utf-8") as fh:
                line = fh.read().strip()
            data = json.loads(line)
        except Exception:
            data = None
        if data is None:
            answer = {"label": "insufficient_data", "onset_time": None}
        else:
            answer = process_case(data)
        with open(out_path, "w", encoding="utf-8") as fh:
            fh.write(json.dumps(answer) + "\n")


if __name__ == "__main__":
    main()
