"""Small exact checks for proof.md. Run with python -B -I -S check.py."""
from fractions import Fraction as F
from math import prod


def require(condition, label):
    if not condition:
        raise ValueError(label)


alpha_gap, slow, fast, d = map(F, ("1.05", "1.105", "1.48", "1.104"))
normal_cap, fast_cap = map(F, ("1.161", "1.554"))


def check_scales(gap, schedule, absorb=d):
    # Compute the upper envelope anew if a negative test changes the gap.
    lower = [fast if flag else slow for flag in schedule]
    upper = [max(x * gap, fast_cap if flag else normal_cap)
             for x, flag in zip(lower, schedule)]
    require(gap**2 < absorb < min(lower), "two successors or walk cost")
    # Pair bounds at every location in the cycle, including its wrap.
    capacity, costs = [], []
    for i in range(10):
        pair = upper[i] * upper[(i + 1) % 10]
        capacity.append(absorb * pair)
        costs.append(2 * absorb - 1 / pair)
    require(max(capacity) < 2, "replication exceeds the capacity test")
    require(max(costs) < F("1.66"), "global cost")
    ordinary = [costs[i] for i in range(10)
                if not schedule[i] and not schedule[(i+1) % 10]]
    require(max(ordinary) < F("1.47"), "ordinary pair cost")

    def growth(start, stop):
        # Lower exponent from t_start to t_stop.
        return prod(lower[j % 10] for j in range(start + 1, stop + 1))

    # Independent check per summand, without using the proof's grouped sums.
    # A cost at j is expressed in powers of t_(j+1).
    for i in range(10):
        for j in range(i - 25, i - 13):
            require(costs[j % 10] < growth(j + 1, i), "truncation")
        if schedule[i]:
            for j in range(i - 25, i - 1):
                require(costs[j % 10] < growth(j + 1, i), "moving band")
            require(F("1.66") < growth(i+1, i+10), "lift tail")
    return max(capacity), max(ordinary), max(costs)


def reject(label, operation):
    try:
        operation()
    except ValueError as error:
        print("REJECT", label, "-", error)
    else:
        raise AssertionError("negative control passed: " + label)


def check_offsets():
    # Columns well inside a segment. Test the actual translated block IDs.
    count = 0
    for size in range(2, 25):
        for index in range(2*size, 3*size):
            for n in range(1, 2*size + 1):
                same = sum((index - a)//size == (index + n - a)//size
                           for a in range(size))
                require(same == max(size - n, 0), "offset counts")
                count += 1
    return count


def check_cover(windows):
    # Ranges here are half-open, as in the final passage to the limit.
    for n in range(windows[0][0], windows[-1][1]):
        hits = [i for i, (lo, hi) in enumerate(windows) if lo <= n < hi]
        require(len(hits) == 1, f"missing or overlapping time {n}")
        i = hits[0]
        require(max(1 - F(n, windows[i][0]), 0) == 0, "first coefficient")
        require(all(n <= hi for _, hi in windows[i:]), "later applicability")


def check_induction():
    # With error constant 10 and comparison constant 1, the inequality
    # needed for ten-step contraction reduces to a rational inequality.
    for i in range(800, 900):
        for offset in range(10):
            value = (1 - F(30, i + offset)) / i**2
            value += sum(F(1, (j+10)**3) for j in range(i, i+10))
            require(value <= F(1, (i+10)**2), "ten-step comparison")


def main():
    cycle = [True] + [False]*9
    require(alpha_gap*slow <= normal_cap and alpha_gap*fast == fast_cap,
            "first-passage rounding")
    cap, local, total = check_scales(alpha_gap, cycle)
    print("PASS two successive marks", alpha_gap**2, "<", d, "<", slow)
    print("PASS maximum replication exponent", cap, "< 2")
    print("PASS ordinary derivative exponent", local, "< 147/100")
    print("PASS global derivative exponent", total, "< 83/50")
    require(slow**8 * fast > F("1.66") and slow**13 > F("1.66")
            and fast > F("1.47"), "grouped lags")
    print("PASS 10 stage residues, grouped and individual derivative lags")
    require(1 < F("1.04") < alpha_gap, "strictness witness")
    print("PASS exponent ordering for the continued-fraction example")
    print("PASS exact translated block counts", check_offsets())
    check_cover([(5, 11), (11, 20), (20, 34)])
    check_induction()
    print("PASS half-open time windows and 1000 contraction samples")
    reject("walk power too small", lambda: check_scales(alpha_gap, cycle, F("1.102")))
    reject("larger gap with unchanged schedule",
           lambda: check_scales(F("1.06"), cycle))
    reject("adjacent fast stages",
           lambda: check_scales(alpha_gap, [True, True] + [False]*8))
    # Keep the band at zero but omit the speedup there.
    reject("ordinary speed at the moving band",
           lambda: require(local < slow, "local cost exceeds allowed growth"))
    reject("skipped endpoint", lambda: check_cover([(5, 11), (12, 20), (20, 34)]))
    print("Scope: finite arithmetic and block checks only. No map simulation or official verdict.")


if __name__ == "__main__":
    main()
