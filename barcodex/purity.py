"""
S5 purity noise: which targets of a barcode are background noise (template switching, chimeras,
index hopping) and do not count in the barcode's purity.

Used when --min_purity_reads is not set.  For one barcode, with the target read counts after
target clustering sorted high -> low (c1 >= c2 >= ... >= cn):

  1. 2-means on log1p(count): the cut k (1 <= k < n) with the smallest within-group sum of squares
     splits the targets into signal (c1..ck) and noise (ck+1..cn).  Exact in 1D: every cut is
     tried with prefix sums, O(n).
     log1p instead of log: both treat high counts the same (log1p(c) ~ log(c)), but log1p
     compresses the low end (1 -> 2 is 0.41 instead of 0.69), where differences are mostly
     counting noise, so the 2-means is drawn to the large gaps and not to 2-vs-1 splits.
  2. beta-binomial test: is the smallest signal target ck clearly above the noise targets?
     If ck and the m = n - k noise targets all had the same mean, with negative-binomial read
     counts of size r (PCR makes read counts overdispersed: variance = mu + mu^2 / r), then given
     T = ck + (sum of the noise reads), ck ~ BetaBinomial(T, r, m * r).  The cut is real when
     P(X >= ck) < alpha.
     Low counts: the test behaves like a Poisson test (the difference must beat counting noise);
     high counts: like a ratio test (ck must be several times the noise level, set by r).
  3. cut real   -> the noise reads are not counted in the purity;
     cut not real -> nothing is removed (signal and noise cannot be told apart).

The work is done on the DISTINCT count patterns of the multi-target barcodes (low-coverage
patterns such as 2,1,1 repeat across millions of barcodes), so each pattern is solved once.
"""

import math

# a tail term this small next to the tail sum ends the summation
TAIL_TOL = 1e-12


def two_means_cut(counts):
    """
    Exact 1D 2-means on log1p(count).
    Parameters:
            -- counts: list[int]: target read counts of one barcode, sorted high -> low, len >= 2
    Returns:
            -- int: k = number of signal targets (1 <= k < len(counts)); 0 when all counts are
               equal (no split)
    """
    # step1 : no split when all targets have the same count
    n = len(counts)
    if counts[0] == counts[-1]:
        return 0
    # step2 : prefix sums of x and x^2, x = log1p(count)
    xs = [math.log1p(c) for c in counts]
    total1 = sum(xs)
    total2 = sum(x * x for x in xs)
    # step3 : try every cut; ties go to the larger k (more targets kept as signal)
    best_ss, best_k = None, 0
    sum1 = sum2 = 0.0
    for k in range(1, n):
        x = xs[k - 1]
        sum1 += x
        sum2 += x * x
        right1, right2 = total1 - sum1, total2 - sum2
        ss = (sum2 - sum1 * sum1 / k) + (right2 - right1 * right1 / (n - k))
        if best_ss is None or ss <= best_ss + 1e-12:
            best_ss, best_k = ss, k
    return best_k


def beta_binomial_tail_below(a, total, alpha_bb, beta_bb, level):
    """
    Whether P(X >= a) < level for X ~ BetaBinomial(total, alpha_bb, beta_bb).
    The tail is summed upwards from a and stops early once it reaches level (not significant)
    or once the terms become negligible.
    Parameters:
            -- a: int: observed count
            -- total: int: number of trials (a <= total)
            -- alpha_bb, beta_bb: float: beta-binomial shape parameters (> 0)
            -- level: float: significance level
    Returns:
            -- bool: True when the upper tail P(X >= a) is below level
    """
    # step1 : at or below the mean the tail is large: not significant
    if a * (alpha_bb + beta_bb) <= total * alpha_bb:
        return False
    # step2 : log pmf at a = log C(total, a) + log B(a + alpha, total - a + beta) - log B(alpha, beta)
    lg = math.lgamma
    log_pmf = (lg(total + 1) - lg(a + 1) - lg(total - a + 1)
               + lg(a + alpha_bb) + lg(total - a + beta_bb) - lg(total + alpha_bb + beta_bb)
               - lg(alpha_bb) - lg(beta_bb) + lg(alpha_bb + beta_bb))
    term = math.exp(log_pmf)
    tail = term
    # step3 : sum upwards with pmf(k+1) / pmf(k) = (total-k)/(k+1) * (k+alpha)/(total-k-1+beta)
    #      |----   substep beyond the mean the terms only decrease (unimodal when alpha >= 1 or
    #      |----   substep beta >= 1), so a negligible decreasing term ends the sum
    k = a
    while k < total:
        if tail >= level:
            return False
        ratio = (total - k) / (k + 1) * (k + alpha_bb) / (total - k - 1 + beta_bb)
        term *= ratio
        tail += term
        k += 1
        if ratio < 1.0 and term < TAIL_TOL * tail and (alpha_bb >= 1.0 or beta_bb >= 1.0):
            break
    return tail < level


def noise_reads(counts, alpha, nb_size):
    """
    Reads of the noise targets of one barcode (0 when signal and noise cannot be separated).
    Parameters:
            -- counts: list[int]: target read counts of one barcode, sorted high -> low
            -- alpha: float: significance level of the beta-binomial test (--noise_alpha)
            -- nb_size: float: negative-binomial size r of the read counts (--noise_nb_size)
    Returns:
            -- int: reads to leave out of the purity
    """
    # step1 : a single target has no noise
    if len(counts) < 2:
        return 0
    # step2 : 2-means cut on log1p counts
    k = two_means_cut(counts)
    if k == 0:
        return 0
    # step3 : smallest signal target against the noise targets
    smallest = counts[k - 1]
    noise = counts[k:]
    noise_sum = sum(noise)
    if beta_binomial_tail_below(smallest, smallest + noise_sum, nb_size, len(noise) * nb_size,
                                alpha):
        return noise_sum
    return 0


def pattern_noise_file(patterns, out_path, alpha, nb_size):
    """
    Solve every distinct count pattern and write the ones with noise to a TSV file.
    Parameters:
            -- patterns: iterable of str: count patterns 'c1,c2,...' (sorted high -> low)
            -- out_path: str: output TSV (pattern \t noise_reads), no header
            -- alpha: float: --noise_alpha
            -- nb_size: float: --noise_nb_size
    Returns:
            -- tuple: (number of patterns, number of patterns with noise removed)
    """
    n_patterns = n_noisy = 0
    with open(out_path, "w") as fo:
        for pattern in patterns:
            n_patterns += 1
            reads = noise_reads([int(c) for c in pattern.split(",")], alpha, nb_size)
            if reads:
                n_noisy += 1
                fo.write(f"{pattern}\t{reads}\n")
    return n_patterns, n_noisy
