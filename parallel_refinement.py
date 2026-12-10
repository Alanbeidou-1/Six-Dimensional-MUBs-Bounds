"""Silent multiprocessing search for a stronger six-dimensional MUB bound.

Run from the directory containing edge_refinement_v2.py. The output files are
append-only. All CSV endpoints and targets are integers in units of 10^-12.
The starting bound and outcome constraints are from 六维量子测量.ipynb.
"""

import argparse
import csv
import json
import multiprocessing as mp
import os
import signal
import sys
import traceback
from collections import Counter, deque
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from fractions import Fraction
from functools import partial
from itertools import chain, combinations_with_replacement
from pathlib import Path
from time import perf_counter
from uuid import uuid4

from edge_refinement_v2 import (
    SCALE, TARGET, mul_hi, mul_lo, prepare, refine_box, row_deficit, split_box, sqrt_hi, sqrt_lo,
)


GAP = 60_000_000             # 0.006 percentage points
POLAR = 1_600_000_000        # 0.16 percentage points
FLOOR_F = 37_140_000_000     # Notebook's total squared-deviation certificate
MAX_TARGET = 51_498_000_000  # Largest 10^-6 grid point below the witness
WITNESS_CAP = 51_499_000_000  # First 10^-6 grid point above the witness
CSV_FIELDS = (
    "run_id", "target", "depth", "reason", "r_lo", "r_hi", "B_lo", "B_hi",
    "w_lo", "w_hi", "mu_lo", "mu_hi",
)
_worker_config = None


def polarization_cases(target, marks):
    """Precompute the real marginal bounds for each pair of polarized settings.

    A polarized table either has three mixed columns, or one positive, one
    negative and one mixed column. With three mixed columns, each column sum
    has modulus <= t-tau, and B_a <= (t-tau)^2. Otherwise B_a >= 4*tau^2.
    A row containing both signs has |r_a| <= 4*t-2*tau and rounds to a
    spin mark of 2t. Rows of one sign round to 6t and can only occur when
    every column is mixed. The unconstrained third setting allows either mark.
    """
    mixed_cap = (target - POLAR)**2
    b_cap = (2 * target)**2
    r_cap = (6 * target)**2
    mixed_row_cap = (4 * target - 2 * POLAR)**2
    # One-sign rows, mixed rows with three mixed columns, then paired columns.
    types = ((0, mixed_cap, (6 * POLAR)**2, r_cap, 1),
             (0, mixed_cap, 0, mixed_row_cap, 0),
             ((2 * POLAR)**2, b_cap, 0, mixed_row_cap, 0))
    return tuple((a[0] + b[0], a[1] + b[1] + b_cap,
                  a[2] + b[2], a[3] + b[3] + r_cap, marks[a[4] + b[4]:a[4] + b[4] + 2])
                 for a, b in combinations_with_replacement(types, 2))


def prune_by_outcomes(box, target, target_sq, f_hi, cases):
    """Apply the projected strict outcome constraints before complex phases."""
    (r_lo, r_hi), (b_lo, b_hi), (_, w_hi), _ = box
    r_lo_sq, r_hi_sq = r_lo * r_lo, r_hi * r_hi
    b_lo_scaled, b_hi_scaled = b_lo * SCALE, b_hi * SCALE
    dist = min((max(0, r_lo - mark_hi, mark_lo - r_hi)
                for b_min, b_max, r_min, r_max, marks in cases
                if b_lo_scaled <= b_max and b_hi_scaled >= b_min and r_lo_sq <= r_max and r_hi_sq >= r_min
                for mark_lo, mark_hi in marks), default=None)
    if dist is None:
        return "polarization", f_hi

    # The middle of the separated triple has |x| < t-g. Holding this x fixed,
    # the other five deviations in its zero-sum setting maximize their squared
    # sum at a vertex: four endpoints in +/-t must sum to zero, and the
    # remaining deviation is -x. Thus F is strictly below 16t^2+2(t-g)^2.
    gap_cap = 18 * target_sq - mul_lo(4 * target - 2 * GAP, GAP)
    spin = mul_lo(r_lo, r_lo) // 6
    # From the edge triangle, sqrt(3C) >= sqrt((1-r^2)q/2)
    # - sqrt(2B+(1-r^2)w). Enclose both radicands in the safe directions.
    main = mul_lo(SCALE - mul_hi(r_hi, r_hi), SCALE - w_hi) // 2
    incident = 2 * b_hi + mul_hi(SCALE - mul_lo(r_lo, r_lo), w_hi)
    residual = max(0, sqrt_lo(main) - sqrt_hi(incident))
    f_lo = spin + b_lo + mul_lo(residual, residual) // 3
    if f_lo >= gap_cap:
        return "gap", gap_cap
    polarized_cap = 18 * target_sq - row_deficit(dist, target)
    if polarized_cap <= FLOOR_F or f_lo > polarized_cap:
        return "polarization", min(f_hi, polarized_cap)
    f_hi = min(f_hi, gap_cap, polarized_cap)
    if f_hi <= FLOOR_F or f_lo > f_hi:
        return "bounds", f_hi
    return None, f_hi


def initialize_worker(target, marks, patterns, target_sq, max_depth, phase_refinement, phase_start_depth, shared_facets):
    global _worker_config
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    prune = partial(prune_by_outcomes, cases=polarization_cases(target, marks))
    _worker_config = (target, marks, patterns, target_sq, max_depth, prune,
                      phase_refinement, phase_start_depth, shared_facets)


def process_batch(task, budget):
    """Visit at most budget nodes, returning a covering frontier to the parent."""
    target, marks, patterns, target_sq, max_depth, prune, phase_refinement, phase_start_depth, shared_facets = _worker_config
    pending = [task]
    remaining = []
    counts = Counter()
    for _ in range(budget):
        if not pending:
            break
        depth, box = pending.pop()
        phase_levels = phase_refinement if depth >= phase_start_depth else 0
        reason, refined = refine_box(box, target, marks, patterns, target_sq, prune,
                                     phase_refinement=phase_levels, shared_facets=shared_facets)
        if refined is None:
            counts[reason] += 1
            continue
        children = split_box(refined) if depth < max_depth else ()
        if children:
            counts["split"] += 1
            pending.extend((depth + 1, child) for child in children)
        else:
            counts["remaining"] += 1
            remaining.append((depth, "depth_limit" if depth == max_depth else "grid_limit", refined))
    return counts, pending, remaining


def log_event(log, run_id, event, **data):
    log.write(json.dumps({"run_id": run_id, "event": event, **data}, ensure_ascii=False) + "\n")


def save_boxes(writer, run_id, target, boxes):
    for depth, reason, box in boxes:
        writer.writerow((run_id, target, depth, reason, *chain.from_iterable(box)))


def run_search(args, log, csv_file, run_id):
    initial, marks, patterns, target_sq = prepare(args.target)
    writer = csv.writer(csv_file)
    if csv_file.tell() == 0:
        writer.writerow(CSV_FIELDS)
        csv_file.flush()
    queue = deque([(0, initial)])
    active = {}
    counts = Counter()
    batches = 0
    status = "complete"
    started = perf_counter()
    log_event(log, run_id, "start", target=args.target, witness=args.witness, scale=SCALE, workers=args.workers,
              batch_size=args.batch_size, max_depth=args.max_depth, initial=initial,
              phase_refinement=args.phase_refinement, phase_start_depth=args.phase_start_depth,
              shared_facets=args.shared_facets)
    pool = None
    try:
        pool = ProcessPoolExecutor(
            max_workers=args.workers, mp_context=mp.get_context("spawn"),
            initializer=initialize_worker,
            initargs=(args.target, marks, patterns, target_sq, args.max_depth,
                      args.phase_refinement, args.phase_start_depth, args.shared_facets),
        )
        while queue or active:
            while queue and len(active) < args.workers:
                task = queue.popleft()
                # Expose a frontier quickly on startup and after a narrow tail.
                budget = 1 if len(queue) + len(active) < args.workers - 1 else args.batch_size
                try:
                    future = pool.submit(process_batch, task, budget)
                except BaseException:
                    queue.appendleft(task)
                    raise
                active[future] = task
            ready, _ = wait(active, return_when=FIRST_COMPLETED)
            for future in ready:
                tally, pending, remaining = future.result()
                save_boxes(writer, run_id, args.target, remaining)
                csv_file.flush()
                counts.update(tally)
                queue.extendleft(reversed(pending))
                del active[future]
                batches += 1
                log_event(log, run_id, "batch", batch=batches, counts=dict(tally),
                          queued=len(queue), running=len(active))
    except (Exception, KeyboardInterrupt) as error:
        status = "interrupted" if isinstance(error, KeyboardInterrupt) else "failed"
        log_event(log, run_id, status, traceback=traceback.format_exc())
        for future in active:
            future.cancel()
        unfinished = chain(queue, active.values())
        save_boxes(writer, run_id, args.target, ((depth, status, box) for depth, box in unfinished))
        csv_file.flush()
        counts["unprocessed"] = len(queue) + len(active)
    finally:
        if pool is not None:
            pool.shutdown()
    seconds = perf_counter() - started
    unresolved = counts["remaining"] + counts["unprocessed"]
    visited = sum(counts.values()) - counts["unprocessed"]
    if status == "complete" and unresolved:
        status = "unresolved"
    exact = status == "complete" and args.witness
    certified = args.target if status == "complete" and not args.witness else TARGET
    log_event(log, run_id, "finish", status=status, counts=dict(counts), visited=visited,
              unresolved=unresolved, certified_lower=certified, exact_witness=exact, seconds=seconds)
    return status, certified, exact, visited, unresolved, seconds


def target_value(text):
    target = Fraction(text) * SCALE
    if target.denominator != 1 or target.numerator % 1_000_000:
        raise argparse.ArgumentTypeError("use at most six decimal places in probability units")
    if not TARGET <= target <= MAX_TARGET:
        raise argparse.ArgumentTypeError("target must lie between 0.04915 and 0.051498")
    return target.numerator


class QuietParser(argparse.ArgumentParser):
    def error(self, message):
        raise ValueError(message)


def parse_args(argv):
    parser = QuietParser(add_help=False)
    parser.add_argument("--help", "-h", action="store_true")
    target_group = parser.add_mutually_exclusive_group()
    target_group.add_argument("--target", type=target_value)
    target_group.add_argument("--witness", action="store_true")
    cpu_count = getattr(os, "process_cpu_count", os.cpu_count)() or 1
    parser.add_argument("--workers", type=int, default=min(cpu_count, 61) if os.name == "nt" else cpu_count)
    parser.add_argument("--max-depth", type=int, default=44)
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--phase-refinement", type=int, default=0)
    parser.add_argument("--phase-start-depth", type=int, default=40)
    parser.add_argument("--shared-facets", action="store_true")
    parser.add_argument("--output-dir", type=Path, default=Path.cwd())
    args = parser.parse_args(argv)
    if args.workers < 1 or (os.name == "nt" and args.workers > 61):
        parser.error("workers must be positive and at most 61 on Windows")
    if args.max_depth < 0 or args.batch_size < 1:
        parser.error("max-depth must be nonnegative and batch-size must be positive")
    if args.phase_refinement < 0 or args.phase_start_depth < 0:
        parser.error("phase-refinement and phase-start-depth must be nonnegative")
    if args.target is None:
        args.target = WITNESS_CAP if args.witness else target_value("0.04920")
    return args


def summary(lines):
    sys.stdout.write("\n".join(lines) + "\n")


def main(argv=None):
    run_id = uuid4().hex
    output_dir = Path.cwd()
    try:
        args = parse_args(argv)
        if args.help:
            summary(("python parallel_refinement.py [--target 0.04920 | --witness] [--workers N]",
                     "  [--max-depth 44] [--batch-size 2048] [--output-dir DIR]",
                     "  [--shared-facets] [--phase-refinement 0] [--phase-start-depth 40]",
                     "Targets: 0.04915 through 0.051498. --witness tests all strict improvements.",
                     "Results append to run.log and remaining_boxes.csv."))
            return 0
        output_dir = args.output_dir
        output_dir.mkdir(parents=True, exist_ok=True)
        with (output_dir / "run.log").open("a", encoding="utf-8", buffering=1) as log, \
                (output_dir / "remaining_boxes.csv").open("a", newline="", encoding="utf-8") as csv_file:
            status, certified, exact, visited, unresolved, seconds = run_search(args, log, csv_file, run_id)
    except (Exception, KeyboardInterrupt):
        try:
            with (output_dir / "run.log").open("a", encoding="utf-8") as log:
                log_event(log, run_id, "failed", traceback=traceback.format_exc())
        except OSError:
            summary(("Failed to open the result files. Check --output-dir.",))
        else:
            summary(("Search failed. See run.log for details.", f"Run ID {run_id}"))
        return 1
    bound = ("Certified optimum = (sqrt(13)-2)/(18*sqrt(3))" if exact else
             f"Certified lower bound > {100 * certified / SCALE:.6f}% | search cap {100 * args.target / SCALE:.6f}%")
    summary((f"Run {run_id} | {status}", bound,
             f"Visited {visited} | remaining {unresolved} | elapsed {seconds:.2f} s"))
    return 0 if status in ("complete", "unresolved") else 1


if __name__ == "__main__":
    mp.freeze_support()
    raise SystemExit(main())
