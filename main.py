"""Vibration trend classification and onset estimation (stdlib only).

Reads one JSON line {"timestamps": [...], "values": [...]} per .in file in
MAKEFUN_INPUT_DIR, writes {"label": ..., "onset_time": ...} per .out file
in MAKEFUN_OUTPUT_DIR with the same stem.
"""
import json
import math
import os
from statistics import median


def otsu_active(values):
    """Split low inactive-floor readings from active readings in log space.

    Returns a boolean mask. No split (all active) unless the split has a
    clear gap and the low cluster is well below the high cluster.
    """
    n = len(values)
    logs = sorted(math.log10(v) for v in values if v > 0)
    if len(logs) < 4:
        return [True] * n
    # Prefix sums for O(1) between-class variance per candidate split.
    ps = [0.0]
    ps2 = [0.0]
    for x in logs:
        ps.append(ps[-1] + x)
        ps2.append(ps2[-1] + x * x)
    total, total2 = ps[-1], ps2[-1]
    best = None
    for k in range(2, len(logs) - 1):
        gap = logs[k] / logs[k - 1] if logs[k - 1] != 0 else 1.0
        # gap in log10 units: ratio of values
        ratio = 10 ** (logs[k] - logs[k - 1])
        if ratio < 1.35:
            continue
        m0, m1 = k, len(logs) - k
        mean0, mean1 = ps[k] / m0, (total - ps[k]) / m1
        if mean1 - mean0 < math.log10(2.0):
            continue
        # between-class variance
        var = m0 * m1 / len(logs) * (mean1 - mean0) ** 2
        if best is None or var > best[0]:
            best = (var, k, mean0, mean1)
    if best is None:
        return [True] * n
    _, k, mean0, mean1 = best
    if 10 ** mean0 > 0.45 * 10 ** mean1:
        return [True] * n
    thr = 10 ** ((logs[k - 1] + logs[k]) / 2.0)
    return [v > thr for v in values]


def medfilt(xs, w=5):
    """Centered running median (window w); kills isolated glitches."""
    n = len(xs)
    h = w // 2
    out = []
    for i in range(n):
        lo = max(0, i - h)
        hi = min(n, i + h + 1)
        out.append(median(xs[lo:hi]))
    return out


def classify(ts, vs):
    active = otsu_active(vs)
    ta = [t for t, a in zip(ts, active) if a]
    va = [v for v, a in zip(vs, active) if a]
    n = len(ta)
    if n < 15:
        return "insufficient_data", None
    if ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    vc = medfilt(va)
    # Baseline from the first 20 cleaned active readings (robust to a
    # brief early restart transient: only a few of 20 are affected).
    base_seg = vc[:20]
    b0 = median(base_seg)
    mad = median([abs(x - b0) for x in base_seg]) or 0.0
    delta = max(0.15 * b0, 3.0 * mad)
    thr = b0 + delta

    def persistent(i):
        nxt = vc[i:i + 12]
        if len(nxt) < 7:
            return False
        return median(nxt) > thr and sum(1 for x in nxt if x > thr) >= 0.6 * len(nxt)

    # First persistent departure from baseline.
    onset = None
    for i in range(6, n):
        if vc[i] > thr and persistent(i):
            j = i
            while j > 0 and vc[j - 1] > b0 + 0.75 * delta:
                j -= 1
            onset = j
            break
    if onset is not None:
        pre = [t for t in ta if t < ta[onset]]
        post = [(t, v) for t, v in zip(ta, vc) if t >= ta[onset]]
        if (len(pre) >= 6 and pre and pre[-1] - pre[0] >= 10
                and len(post) >= 7 and post[-1][0] - post[0][0] >= 14):
            post_v = [v for _, v in post]
            peak = max(post_v)
            k = len(post_v) // 3
            early = median(post_v[:max(k, 1)])
            late = median(post_v[-max(k, 1):])
            if late <= b0 + 0.6 * (peak - b0):
                return "spike_recovery", ta[onset]
            if late - early > 0.25 * (early - b0):
                return "sustained_rise", ta[onset]
            return "step_stable", ta[onset]
        # Ambiguous between rule C and confirmation: exactly 6
        # post-onset readings, or a post-onset span of 7 to under
        # 14 days, with a solid pre-onset baseline. Not confirmable
        # as a change, and not a no-change call either.
        if (len(pre) >= 6 and pre and pre[-1] - pre[0] >= 10
                and (len(post) == 6
                     or 7 <= post[-1][0] - post[0][0] < 14)):
            return "insufficient_data", None
        # Ambiguous / unconfirmed departure: fall through to rule C.

    # Rule C: clear upward departure only at the very end, 2-6 elevated
    # active readings, last active time within 7 days of the midpoint
    # between the last pre-departure active time and the first tail time.
    tail = 0
    while tail < n and vc[n - 1 - tail] > thr:
        tail += 1
    if 2 <= tail <= 6:
        s = n - tail
        tail_med = median(vc[s:])
        mid = (ta[s - 1] + ta[s]) / 2.0
        if ta[-1] - mid < 7:
            # Not a restart transient (decaying tail) nor a return to an
            # earlier high regime (a matching earlier sustained level).
            first_half = median(vc[s:s + max(tail // 2, 1)])
            last_half = median(vc[s + tail // 2:])
            decaying = last_half < 0.85 * first_half
            earlier = False
            for a in range(0, s - 5):
                if median(vc[a:a + 6]) > thr and abs(median(vc[a:a + 6]) - tail_med) <= 0.15 * tail_med:
                    earlier = True
                    break
            if not decaying and not earlier:
                return "insufficient_data", None
    return "no_change", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(out_dir, exist_ok=True)
    for name in sorted(os.listdir(in_dir)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(in_dir, name), encoding="utf-8") as f:
            data = json.loads(f.readline())
        label, onset = classify(data["timestamps"], data["values"])
        if onset is not None:
            onset = min(max(onset, data["timestamps"][0]), data["timestamps"][-1])
        out = {"label": label, "onset_time": onset}
        stem = name[:-3]
        with open(os.path.join(out_dir, stem + ".out"), "w", encoding="utf-8") as f:
            f.write(json.dumps(out) + "\n")


if __name__ == "__main__":
    main()
