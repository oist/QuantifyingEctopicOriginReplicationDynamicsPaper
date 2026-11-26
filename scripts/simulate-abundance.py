#!/usr/bin/env python3
"""
Simulates a DNA abundance (marker frequency) profile for testing VeloGP.

Replication follows the deterministic model of VeloGP. Every origin fires at t = 0,
and each replisome moves according to the ODE

    dx/dt = +/- 1 / (1 / v(t) + tau(x)),

where v(t) is the fork velocity outside of delay sites, and tau(x) = D_i / len_i inside
delay site i of length len_i, i.e. passing site i takes D_i seconds longer than passing
the same stretch of DNA outside of a delay site. Since v(t) is piecewise constant on a
time grid with spacing --dt, the time spent in a cell of the grid does not depend on x.

As in the reference implementation of the VeloGP test cases (tests/test_velocity_model.py),
the ODE is solved with a forward Euler scheme whose variable time step is chosen such
that each step advances the replisome by exactly one base pair,

    t_(k+1) = t_k + 1 / v(t_k) + tau(cell_k),    x_(k+1) = x_k +/- 1,

and each position is replicated by the replisome that arrives there first. Replisomes
stop when they reach a position that a replisome moving in the opposite direction has
already replicated. The abundance of position x in an exponentially growing population
with growth rate lambda is P(x) = exp(-lambda * t_rep(x)).

Read counts per window are then drawn from a Gamma-Poisson (negative binomial)
distribution with mean mu_w proportional to the average of P over the window and variance
mu_w + d * mu_w^2, where d is the overdispersion. The expected counts sum to the library
size. The abundance file contains the columns VeloGP uses by default
(seq, midpoint, coverage_ratio, coverage_ratio_stderr, ratio_mappable). As in
MFASeqPipeline, the std. error is the Poissonian one; the overdispersion is left to the
error model of VeloGP (--error-model).

The v(t) expression is evaluated by numpy on an array of time points t (in seconds since
the origins fired). It may use
  t   time [s] (numpy array)
  v0  the baseline velocity --v0 [bp/s]
  C   the nominal replication period [s], i.e. the time the replisomes need to replicate
      the genome with constant velocity v0 (including the delays at the delay sites)
  T   the doubling time [s]
  L   the genome length [bp]
  np, math
e.g. "v0 * (0.75 + 0.5 * np.clip(t / C, 0, 1))" for a velocity that increases linearly
from 0.75 v0 to 1.25 v0 over the replication period.
"""

from __future__ import annotations

import argparse
import gzip
import math
import sys
import zlib

import numpy as np


def open_output(filename: str):
    return gzip.open(filename, "wt") if filename.endswith(".gz") else open(filename, "wt")


def read_bed(filename: str) -> dict[str, tuple[str, int, int]]:
    """ Reads a BED file, returns a dictionary name -> (chrom, start, end) """
    sites = {}
    with open(filename) as f:
        for line in f:
            line = line.rstrip("\n")
            if (line.strip() == "") or line.startswith(("#", "track", "browser")):
                continue
            fields = line.split("\t")
            if len(fields) < 4:
                raise ValueError(f"BED file {filename} must have at least 4 columns: {line}")
            name = fields[3]
            if name in sites:
                raise ValueError(f"site {name} occurs multiple times in {filename}")
            sites[name] = (fields[0], int(fields[1]), int(fields[2]))
    return sites


def parse_delays(spec: str) -> dict[str, float]:
    """ Parses name=delay,name=delay,... """
    delays = {}
    for item in filter(None, (s.strip() for s in spec.split(","))):
        name, sep, value = item.partition("=")
        if not sep:
            raise ValueError(f"delay specification {item} is not of the form name=seconds")
        delays[name.strip()] = float(value)
    return delays


def nominal_replication_time(L: int, origins: list[int], v0: float) -> float:
    """ Time needed to replicate a circular genome with constant velocity v0 and without delays """
    o = sorted(origins)
    gaps = [(o[(i + 1) % len(o)] - o[i]) % L or L for i in range(len(o))]
    return max(gaps) / 2 / v0


def simulate_replication(L: int, origins: list[int], tau: np.ndarray, vt: np.ndarray, dt: float):
    """
    Computes replication times on a circular genome by forward Euler (one base pair per step)

    :param L: genome length
    :param origins: origin positions (0-based), all origins fire at t = 0
    :param tau: tau[i] is the additional time [s] needed to pass base i
    :param vt: vt[k] is the velocity [bp/s] during [k*dt, (k+1)*dt)
    :param dt: time resolution of vt
    :return: (t_rep, owner_origin, owner_direction) arrays of length L, where t_rep[x] is the replication time of
    position x, i.e. the time at which a replisome reaches x, and the owner arrays give the origin index and the
    direction of that replisome
    """
    k = len(origins)
    t_rep = np.full(L, np.inf)
    owner_origin = np.full(L, -1, dtype=np.int64)
    owner_dir = np.zeros(L, dtype=np.int64)
    # Plain python lists, element access is much faster than with numpy arrays in the loop below
    tau_l = tau.tolist()
    step_l = (1.0 / vt).tolist()
    nsteps_max = len(step_l)
    t_rep_l = t_rep.tolist()
    odir_l = owner_dir.tolist()
    oori_l = owner_origin.tolist()
    order = sorted(range(k), key=lambda i: origins[i])
    for j, i in enumerate(order):
        o = origins[i]
        for direction in (+1, -1):
            # Base pairs to travel before reaching the adjacent origin
            o_next = origins[order[(j + direction) % k]]
            steps = ((o_next - o) * direction) % L or L
            t, x = 0.0, o
            p = x % L
            if t < t_rep_l[p]:
                t_rep_l[p], oori_l[p], odir_l[p] = t, i, direction
            for _ in range(steps):
                cell = (x if direction > 0 else x - 1) % L
                ti = int(t / dt)
                if ti >= nsteps_max:
                    raise RuntimeError(f"replication not complete at tmax = {nsteps_max * dt} s, increase --tmax")
                t += step_l[ti] + tau_l[cell]
                x += direction
                p = x % L
                if t < t_rep_l[p]:
                    t_rep_l[p], oori_l[p], odir_l[p] = t, i, direction
                elif odir_l[p] == -direction:
                    # Met a replisome coming from the opposite direction, which (having started at an origin
                    # beyond p) has replicated everything beyond p earlier.
                    break
    t_rep = np.array(t_rep_l)
    assert np.all(np.isfinite(t_rep))
    return t_rep, np.array(oori_l), np.array(odir_l)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genome-length", type=int, required=True, help="length of the (circular) genome [bp]")
    parser.add_argument("--chromosome", default="chr", help="chromosome name, must match the BED file and genome")
    parser.add_argument("--growthrate", type=float, required=True, help="growth rate [1/h]")
    parser.add_argument("--windowsize", type=int, default=1000, help="window size [bp]")
    parser.add_argument("--library-size", type=float, required=True, help="expected total number of reads")
    parser.add_argument("--overdispersion", type=float, default=0.0,
                        help="overdispersion d, read count variance is mu + d * mu^2")
    parser.add_argument("--v0", type=float, required=True, help="baseline fork velocity [bp/s]")
    parser.add_argument("--vt", default="v0", help="python (numpy) expression for v(t) [bp/s], see above")
    parser.add_argument("--sites", required=True, help="BED file containing the origins and delay sites")
    parser.add_argument("--origins", required=True, help="comma-separated names of the sites to use as origins")
    parser.add_argument("--delays", default="",
                        help="comma-separated list name=delay of delay sites and their delays [s]")
    parser.add_argument("--dt", type=float, default=1.0, help="time resolution of v(t) [s]")
    parser.add_argument("--tmax", type=float, default=None,
                        help="maximal replication time [s], defaults to 10 times the nominal replication period")
    parser.add_argument("--seed", default=None, help="random seed (any string)")
    parser.add_argument("--out-abundance", required=True, help="output abundance file")
    parser.add_argument("--out-vt", default=None, help="output file for the true v(t)")
    parser.add_argument("--out-vx", default=None, help="output file for the true delays at the delay sites")
    parser.add_argument("--out-genome", default=None, help="output FASTA file for the (all-N) genome")
    args = parser.parse_args()

    L = args.genome_length
    chrom = args.chromosome
    if args.windowsize <= 0 or args.windowsize > L:
        parser.error("--windowsize must be positive and at most the genome length")

    # Sites
    sites = read_bed(args.sites)
    for name, (c, s, e) in sites.items():
        if c != chrom:
            print(f"WARNING: ignoring site {name} on chromosome {c} != {chrom}", file=sys.stderr)
    origin_names = [s.strip() for s in args.origins.split(",") if s.strip()]
    if len(origin_names) == 0:
        parser.error("at least one origin must be specified")
    origins = []
    for name in origin_names:
        if name not in sites or sites[name][0] != chrom:
            parser.error(f"origin {name} not found on chromosome {chrom} in {args.sites}")
        # Origins lie at the midpoint of their feature, as in VeloGP
        origins.append((sites[name][1] + sites[name][2]) // 2)
    delays = parse_delays(args.delays)
    tau = np.zeros(L)
    for name, d in delays.items():
        if name not in sites or sites[name][0] != chrom:
            parser.error(f"delay site {name} not found on chromosome {chrom} in {args.sites}")
        _, s, e = sites[name]
        if not (0 <= s < e <= L):
            parser.error(f"delay site {name} [{s}, {e}) does not lie within [0, {L})")
        if any(s < o < e for o in origins):
            parser.error(f"delay site {name} contains an origin")
        if np.any(tau[s:e] != 0):
            parser.error(f"delay site {name} overlaps another delay site")
        if d < 0:
            parser.error(f"delay of site {name} is negative")
        tau[s:e] = d / (e - s)

    # Time scales. The nominal replication period C is the replication period for constant velocity v0, including
    # the delays at the delay sites.
    doublingtime = 3600.0 * math.log(2) / args.growthrate
    growthrate_s = args.growthrate / 3600.0
    C0 = nominal_replication_time(L, origins, args.v0)
    tmax = args.tmax if args.tmax is not None else 10 * C0 + tau.sum()
    t_rep_v0, _, _ = simulate_replication(L, origins, tau, np.full(int(math.ceil(tmax / args.dt)), args.v0), args.dt)
    C = float(t_rep_v0.max())
    del t_rep_v0
    print(f"Genome length L = {L} bp, origins at {', '.join(map(str, origins))}", file=sys.stderr)
    print(f"Doubling time T = {doublingtime:.1f} s, nominal replication period C = {C:.1f} s (C/T = {C/doublingtime:.3f})",
          file=sys.stderr)

    # Velocity on the time grid
    tgrid = np.arange(0.0, tmax, args.dt)
    env = {"t": tgrid, "v0": args.v0, "C": C, "T": doublingtime, "L": L, "np": np, "math": math}
    vt = np.asarray(eval(args.vt, {"__builtins__": {}}, env), dtype=float)
    vt = np.broadcast_to(vt, tgrid.shape).copy()
    if not np.all(np.isfinite(vt) & (vt > 0)):
        raise ValueError(f"v(t) = {args.vt} is not positive and finite for all t in [0, {tmax}]")

    # Replication times and abundance
    t_rep, owner_origin, owner_dir = simulate_replication(L, origins, tau, vt, args.dt)
    C_true = float(t_rep.max())
    print(f"Replication period C = {C_true:.1f} s", file=sys.stderr)
    p_bp = np.exp(-growthrate_s * t_rep)

    # Windows [first, last] (0-based, inclusive). The last window may be shorter.
    first = np.arange(0, L, args.windowsize)
    last = np.minimum(first + args.windowsize, L) - 1
    wlen = last - first + 1
    p_win = np.add.reduceat(p_bp, first) / wlen
    midpoint = (first + last) / 2.0

    # Read counts: Gamma-Poisson with mean mu and variance mu + d mu^2
    seed = zlib.crc32(args.seed.encode()) if args.seed is not None else None
    rng = np.random.default_rng(seed)
    mu = args.library_size * p_win * wlen / np.sum(p_win * wlen)
    if args.overdispersion > 0:
        shape = 1.0 / args.overdispersion
        rate = rng.gamma(shape, mu / shape)
    else:
        rate = mu
    count = rng.poisson(rate)
    # Normalize to coverage per bp relative to the genome-wide average, as for the reads per bp of a window
    norm = (count.sum() / L) * wlen
    ratio = count / norm
    ratio_stderr = np.sqrt(count) / norm

    with open_output(args.out_abundance) as f:
        f.write("\t".join(["seq", "first", "midpoint", "last", "windowsize", "count", "p_true",
                           "coverage_ratio", "coverage_ratio_stderr", "ratio_mappable"]) + "\n")
        for i in range(len(first)):
            f.write(f"{chrom}\t{first[i]}\t{midpoint[i]:.1f}\t{last[i]}\t{wlen[i]}\t{count[i]}\t{p_win[i]:.6f}\t"
                    f"{ratio[i]:.6f}\t{ratio_stderr[i]:.6f}\t1\n")

    if args.out_vt is not None:
        nforks = np.zeros(len(tgrid), dtype=np.int64)
        # A replisome is active from 0 until the last position it replicates
        for i in range(len(origins)):
            for direction in (+1, -1):
                sel = (owner_origin == i) & (owner_dir == direction)
                if np.any(sel):
                    nforks += tgrid < t_rep[sel].max()
        with open_output(args.out_vt) as f:
            f.write("t\tvt\tnforks\treplicationtime\n")
            for i in range(len(tgrid)):
                f.write(f"{tgrid[i]:.3f}\t{vt[i]:.5f}\t{nforks[i]}\t{C_true:.3f}\n")

    if args.out_vx is not None:
        with open_output(args.out_vx) as f:
            f.write("chr\tbegin\tend\tlength\tname\tdelay_s\tdelay_rel\tdirection\torigin\tenter\texit\tpassed\n")
            for name, d in delays.items():
                _, s, e = sites[name]
                # Positions s and e are the boundaries of the site. The site is passed completely if both are
                # reached by the same replisome, otherwise the two replisomes meet inside the site.
                ps, pe = s, e % L
                passed = (owner_origin[ps] == owner_origin[pe]) and (owner_dir[ps] == owner_dir[pe])
                # Direction of the replisome entering first
                direction = +1 if t_rep[ps] <= t_rep[pe] else -1
                p_in, p_out = (ps, pe) if direction > 0 else (pe, ps)
                ori = owner_origin[p_in]
                enter = t_rep[p_in]
                exit_ = t_rep[p_out] if passed else float("nan")
                f.write(f"{chrom}\t{s}\t{e}\t{e - s}\t{name}\t{d:.5f}\t{d / C_true:.6f}\t"
                        f"{'+' if direction > 0 else '-'}\t{origin_names[ori]}\t{enter:.3f}\t{exit_:.3f}\t"
                        f"{'true' if passed else 'false'}\n")

    if args.out_genome is not None:
        with open_output(args.out_genome) as f:
            f.write(f">{chrom}\n")
            line = "N" * 80 + "\n"
            for _ in range(L // 80):
                f.write(line)
            if L % 80:
                f.write("N" * (L % 80) + "\n")


if __name__ == "__main__":
    main()
