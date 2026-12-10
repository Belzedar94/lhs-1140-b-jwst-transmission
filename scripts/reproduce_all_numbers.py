#!/usr/bin/env python3
"""Verify the frozen BIO-3B derived measurements with Python 3.10+ and its standard library."""

import ast
import base64
import bisect
import csv
import gzip
import hashlib
import json
import math
import statistics
import struct
import sys
import zipfile
import zlib
from collections import Counter, defaultdict
from itertools import pairwise
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
CARBON = ("CH4.3.3", "CO2.4.3")
TRIALS = 65_536


def read_json(name):
    raw = (DATA / name).read_bytes()
    if name.endswith(".gz"):
        raw = gzip.decompress(raw)
    return json.loads(raw)


def table(name):
    opener = gzip.open if name.endswith(".gz") else open
    with opener(DATA / name, "rt", encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check(label, actual, reference, abs_tol=2e-7, rel_tol=3e-9):
    require(
        math.isclose(actual, reference, abs_tol=abs_tol, rel_tol=rel_tol),
        f"{label}: computed {actual:.16g}, reference {reference:.16g}",
    )
    return actual


def probability(label, actual, reference):
    return check(label, actual, reference, abs_tol=1e-300, rel_tol=3e-8)


def check_files():
    entries = {}
    for line in (DATA / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        digest, name = line.split("  ", 1)
        require(name == Path(name).name and name not in entries, "Invalid data receipt")
        entries[name] = digest
    require(
        set(entries) == {p.name for p in DATA.iterdir() if p.name != "SHA256SUMS"},
        "Data file list differs from SHA256SUMS",
    )
    for name, digest in entries.items():
        require(
            hashlib.sha256((DATA / name).read_bytes()).hexdigest() == digest,
            f"SHA-256 mismatch for {name}",
        )


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b, strict=True))


def cholesky(matrix):
    lower = []
    for i, row in enumerate(matrix):
        v = []
        for j in range(i):
            v.append((row[j] - dot(v, lower[j][:j])) / lower[j][j])
        v.append(math.sqrt(row[i] - dot(v, v)))
        lower.append(v)
    return lower


def whiten(lower, values):
    out = []
    for row, y in zip(lower, values, strict=True):
        out.append((y - dot(row[:-1], out)) / row[-1])
    return out


def solve_cholesky(lower, rhs):
    result = whiten(lower, rhs)
    for i in reversed(range(len(result))):
        result[i] = (
            result[i]
            - math.fsum(lower[j][i] * result[j] for j in range(i + 1, len(result)))
        ) / lower[i][i]
    return result


def ols(columns, y):
    normal = [[dot(a, b) for b in columns] for a in columns]
    lower = cholesky(normal)
    return solve_cholesky(lower, [dot(x, y) for x in columns]), lower


def chi_survival(chi2, dof):
    if chi2 == 0:
        return 1.0
    x = chi2 / 2
    shape = 0.5 if dof % 2 else 1.0
    terms = [math.erfc(math.sqrt(x)) if dof % 2 else math.exp(-x)]
    while shape < dof / 2:
        terms.append(math.exp(-x + shape * math.log(x) - math.lgamma(shape + 1)))
        shape += 1
    return min(1.0, math.fsum(terms))


def percentile(sorted_values, fraction):
    index = (len(sorted_values) - 1) * fraction
    lo, hi = math.floor(index), math.ceil(index)
    return sorted_values[lo] + (index - lo) * (sorted_values[hi] - sorted_values[lo])


def wilson(hits, n):
    z = statistics.NormalDist().inv_cdf(0.975)
    mid = (hits + z * z / 2) / (n + z * z)
    half = z * math.sqrt(hits * (n - hits) / n + z * z / 4) / (n + z * z)
    return max(0.0, mid - half), min(1.0, mid + half)


def check_astrometry(astrometry):
    """Cross-check ESA's J2000 position by rectilinear propagation of the catalogued space motion."""
    g = astrometry["gaia_catalogue_row"]
    ra, dec = map(math.radians, (g["ra"], g["dec"]))
    cos, sin = math.cos, math.sin
    direction = (cos(ra) * cos(dec), sin(ra) * cos(dec), sin(dec))
    east, north = (
        (-sin(ra), cos(ra), 0),
        (-cos(ra) * sin(dec), -sin(ra) * sin(dec), cos(dec)),
    )
    mas_to_rad = math.radians(1 / 3_600_000)
    distance_km = 3.085677581491367e13 * 1000 / g["parallax"]
    radial_rate = g["radial_velocity"] * 31_557_600 / distance_km
    dt = 2000.0 - g["ref_epoch"]
    x, y, z = [
        r + dt * (r * radial_rate + mas_to_rad * (a * g["pmra"] + b * g["pmdec"]))
        for r, a, b in zip(direction, east, north)
    ]
    check(
        "host J2000 RA",
        math.degrees(math.atan2(y, x)) % 360,
        astrometry["ra_j2000_deg"],
        1e-8,
        0,
    )
    check(
        "host J2000 Dec",
        math.degrees(math.atan2(z, math.hypot(x, y))),
        astrometry["dec_j2000_deg"],
        1e-8,
        0,
    )


def numeric_arrays(filename):
    """Read the released 1-D and 2-D float64 NPY arrays using the standard library."""
    arrays = {}
    with zipfile.ZipFile(DATA / filename) as archive:
        for member in archive.namelist():
            with archive.open(member) as f:
                require(
                    f.read(8) == b"\x93NUMPY\x01\x00", f"Invalid NPY header in {member}"
                )
                (header_len,) = struct.unpack("<H", f.read(2))
                header = ast.literal_eval(f.read(header_len).decode("latin-1").strip())
                shape = header["shape"]
                require(
                    len(shape) in (1, 2) and header["descr"] in ("<f8", ">f8"),
                    "Unexpected NPY format",
                )
                values = struct.unpack(
                    header["descr"][0] + str(math.prod(shape)) + "d", f.read()
                )
                if len(shape) == 1:
                    arrays[member[:-4]] = values
                else:
                    n, m = shape
                    require(n == m, "Expected square covariance")
                    rows = [values[i * m : (i + 1) * m] for i in range(n)]
                    arrays[member[:-4]] = (
                        list(zip(*rows)) if header["fortran_order"] else rows
                    )
    return arrays


def by_visit(rows):
    groups = defaultdict(list)
    for row in rows:
        groups[row["visit"]].append(row)
    return groups


def validate_inventory(s, qc, ma, spec):
    visits = s["visits"]
    target = s["target"]
    curve = by_visit(table("white_light.csv.gz"))
    (triage,) = table("triage_summary.csv")
    ids = {x["association"].split("_")[0] for x in ma["inputs"]}
    require(
        len(visits) == len(set(visits))
        and set(visits) == ids == set(qc) == set(curve) == set(spec),
        "Visit inventory mismatch",
    )
    require(
        triage["planet"] == ma["target"] == target
        and int(triage["clean_transits"]) == len(visits)
        and int(triage["acquired"]) == len(visits)
        and triage["latest_release"] == max(q["release"] for q in qc.values()),
        "Archive ledger mismatch",
    )
    require(
        len({round(qc[v]["events"][0]["center_bjd"], 2) for v in visits})
        == len(visits),
        "Duplicated physical transit",
    )
    for v, block in zip(visits, s["blocks"], strict=True):
        q = qc[v]
        require(
            q["target"] == target
            and q["events"][0]["name"] == target
            and q["association"].split("_")[0] == v,
            f"Wrong target or event in {v}",
        )
        require(
            all(r["target"] == target and r["accepted_visit"] == "1" for r in curve[v]),
            f"White curve {v}",
        )
        require(
            block["blank_trials"] == ma["calibration"]["trials"] == TRIALS
            and block["train"] == ma["calibration"]["training"] == 2048,
            "Trial inventory mismatch",
        )
        times = [float(r["bjd_tdb"]) for r in curve[v]]
        cadence = statistics.median(b - a for a, b in pairwise(times)) * 1440
        check(
            v + " block duration",
            block["block_cells"] * cadence,
            block["block_minutes"],
            0.00002,
        )
        for row, b in zip(spec[v], q["bins"], strict=True):
            require(
                row["target"] == target
                and row["mode"] == q["mode"]
                and row["detector"] == b["detector"],
                f"Spectral bin identity in {v}",
            )
            for col, field in (
                ("depth_ppm", "depth"),
                ("sigma_ppm", "error"),
                ("lo_um", "lo"),
                ("hi_um", "hi"),
                ("beta", "beta"),
                ("mock_ppm", "mock"),
                ("odd_ppm", "odd"),
                ("even_ppm", "even"),
            ):
                require(float(row[col]) == b[field], f"{v} spectral {col}")
            require(
                (float(row["ratio_depth_ppm"]) if row["ratio_depth_ppm"] else None)
                == b.get("ratio_depth"),
                f"{v} reference depth",
            )
    require(
        Counter(triage["modes"].split(" | "))
        == Counter(q["mode"] for q in qc.values()),
        "Instrument counts",
    )
    astro = ma["astrometry"]
    pos = astro["position"]
    if "gaia_dr4" in astro:
        raw = astro["gaia_dr4"]
        check_astrometry(
            {
                "gaia_catalogue_row": {
                    k: float(v) for k, v in raw.items() if k != "source_id"
                },
                "ra_j2000_deg": pos["ra_deg"],
                "dec_j2000_deg": pos["dec_deg"],
            }
        )
    else:

        def degrees(text):
            d, m, sec = map(float, text.split())
            return math.copysign(abs(d) + m / 60 + sec / 3600, d)

        check("J2000 RA", 15 * degrees(pos["ra_hms"]), pos["ra_deg"], 1e-12, 0)
        check("J2000 Dec", degrees(pos["dec_dms"]), pos["dec_deg"], 1e-12, 0)
    if "same_host_comparison" in ma:
        sibling = ma["same_host_comparison"]
        accepted = sibling["accepted_visit_ids"]
        require(
            sibling["target"].rsplit(" ", 1)[0] == target.rsplit(" ", 1)[0]
            and sibling["target"] != target
            and len(set(accepted)) == len(accepted)
            and set(accepted).isdisjoint(sibling["excluded"])
            and set(accepted).isdisjoint(visits),
            "Same-host comparison inventory",
        )
        programs = ", ".join(sorted({str(int(v[2:7])) for v in accepted}))
        print(
            f"Same-host comparison, {sibling['target']}: {len(accepted)} accepted visits in programs {programs}."
        )
    return triage


def empirical(sorted_values, score):
    return (len(sorted_values) - bisect.bisect_left(sorted_values, score) + 1) / (
        len(sorted_values) + 1
    )


class EmpiricalDistribution:
    """A binned blank distribution with exact samples at every queried rank or threshold."""

    def __init__(self, data):
        self.data = data
        self.counts = data["counts"]
        require(sum(self.counts) == TRIALS, "Incomplete empirical distribution")
        for idx, values in data["within_bin"].items():
            require(
                len(values) == self.counts[int(idx)] and values == sorted(values),
                "Invalid samples in exact empirical bin",
            )

    def tail(self, value):
        idx = min(
            len(self.counts) - 1,
            max(0, math.floor((value - self.data["start"]) / self.data["width"])),
        )
        samples = self.data["within_bin"][str(idx)]
        above = (
            sum(self.counts[idx + 1 :])
            + len(samples)
            - bisect.bisect_left(samples, value)
        )
        return (above + 1) / (TRIALS + 1)

    def at_rank(self, rank):
        for i, count in enumerate(self.counts):
            if rank < count:
                return self.data["within_bin"][str(i)][rank]
            rank -= count
        raise ValueError("Rank outside blank distribution")

    def quantile(self, fraction):
        pos = (TRIALS - 1) * fraction
        lo, hi = math.floor(pos), math.ceil(pos)
        a, b = self.at_rank(lo), self.at_rank(hi)
        return a + (pos - lo) * (b - a)


def quadratic(x, mat):
    return dot(x, [dot(row, x) for row in mat])


def grey_columns(bins, lower):
    detectors = sorted({b["detector"] for b in bins})
    return [whiten(lower, [float(b["detector"] == d) for b in bins]) for d in detectors]


def without_levels(vector, columns):
    coefs, _ = ols(columns, vector)
    return [v - dot(coefs, row) for v, row in zip(vector, zip(*columns), strict=True)]


def score_models(s, qc, factors):
    def residual_score(visits, predicted):
        offset = 0
        total = []
        for v in visits:
            bins = qc[v]["bins"]
            residual = [
                b["depth"] - p
                for b, p in zip(
                    bins, predicted[offset : offset + len(bins)], strict=True
                )
            ]
            w = whiten(factors[v + "_0"], residual)
            total.append(dot(w, w))
            offset += len(bins)
        require(offset == len(predicted), "Model prediction length")
        return math.fsum(total)

    print("Model         chi2    dof         BIC")
    for key, m in s["models"].items():
        value = residual_score(s["visits"], m["fit"])
        n = len(m["fit"])
        k = len(m["offsets"]) + len(m["parameters"]) + int(bool(m["gases"]))
        require(k == m["k"] and n - k == m["dof"], key + " model dimension")
        check(key + " chi2", value, m["chi2"])
        check(key + " BIC", value + k * math.log(n), m["bic"])
        if m["dof"] > 0:
            probability(
                key + " goodness of fit", chi_survival(value, m["dof"]), m["p_gof"]
            )
        if m["gases"]:
            start = 2 + 2 * len(s["visits"])
            ratios = [10**x for x in m["parameters"][start : start + len(m["gases"])]]
            denom = 1 + sum(ratios)
            for gas, r in zip(m["gases"], ratios):
                check(key + " " + gas, r / denom, m["opacity_mixture_fractions"][gas])
            check(
                key + " grey fraction",
                1 / denom,
                m["opacity_mixture_fractions"]["gray_background"],
            )
        print(f"{key:5s} {value:12.4f} {m['dof']:6d} {m['bic']:11.4f}")
    return residual_score


def shared_spectrum(visits, qc, factors, field, suffix, reference):
    """Solve the common colors with one grey level per visit/detector.

    A connected set of wavelengths has one unconstrained additive constant. Impose zero
    mean in each such set to match the minimum-norm solution in the original SVD fit.
    """
    waves = sorted({b["wave"] for v in visits for b in qc[v]["bins"]})
    n = len(waves)
    parent = list(range(n))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    gram, rhs = [[0.0] * n for _ in waves], [0.0] * n
    design = []
    flat = groups = bins_used = 0
    for v in visits:
        bins = qc[v]["bins"]
        lower = factors[v + suffix]
        cols = grey_columns(bins, lower)
        for detector in {b["detector"] for b in bins}:
            active = [waves.index(b["wave"]) for b in bins if b["detector"] == detector]
            for i in active[1:]:
                parent[root(i)] = root(active[0])
        y = without_levels(whiten(lower, [b[field] for b in bins]), cols)
        X = [
            without_levels(whiten(lower, [float(b["wave"] == w) for b in bins]), cols)
            for w in waves
        ]
        design.append((X, y))
        flat += dot(y, y)
        groups += len(cols)
        bins_used += len(y)
        for i, col in enumerate(X):
            rhs[i] += dot(col, y)
            for j, other in enumerate(X):
                gram[i][j] += dot(col, other)
    components = [root(i) for i in range(n)]
    sizes = Counter(components)
    null = [[1 / sizes[i] if i == j else 0.0 for j in components] for i in components]
    factor = cholesky([[a + b for a, b in zip(row, p)] for row, p in zip(gram, null)])
    fit = solve_cholesky(factor, rhs)
    for i, (w, ref) in enumerate(zip(waves, reference["spectrum"], strict=True)):
        diag = solve_cholesky(factor, [float(j == i) for j in range(n)])[i] - null[i][i]
        require(w == ref["wave"], "Common wavelength")
        check("Common spectrum depth", fit[i], ref["relative_ppm"], 2e-6)
        check("Common spectrum error", math.sqrt(max(0, diag)), ref["sigma_ppm"], 2e-6)
        require(
            sum(any(b["wave"] == w for b in qc[v]["bins"]) for v in visits)
            == ref["visits"],
            "Common wavelength count",
        )
    chi = sum(
        sum((val - dot(fit, row)) ** 2 for row, val in zip(zip(*X), y))
        for X, y in design
    )
    df = bins_used - groups - n + len(sizes)
    require(df == reference["dof"], "Common-spectrum degrees of freedom")
    check("Common spectrum chi2", chi, reference["chi2"])
    probability("Common spectrum survival", chi_survival(chi, df), reference["p"])
    return flat, bins_used - groups


def controls(s, evidence, qc, factors):
    for suffix, key in (("_1", "oot_mock"), ("_2", "odd_even")):
        ref = s["controls"][key]
        shape = absolute = df = 0
        for v in s["visits"]:
            bins = qc[v]["bins"]
            raw = [
                b["mock"] if key == "oot_mock" else b["odd"] - b["even"] for b in bins
            ]
            cols = grey_columns(bins, factors[v + suffix])
            y = whiten(factors[v + suffix], raw)
            r = without_levels(y, cols)
            shape += dot(r, r)
            absolute += dot(y, y)
            df += len(y) - len(cols)
        require(df == ref["dof"], key + " degrees of freedom")
        for measure, value, label in (
            ("shape", shape, ""),
            ("absolute", absolute, "absolute_"),
        ):
            check(key + measure, value, ref[label + "chi2"])
            blank = EmpiricalDistribution(evidence["controls"][key][measure])
            require(
                blank.tail(value) == ref[label + "empirical_p"],
                key + " blank exceedances",
            )
    ref = s["stellar_corrected_consistency"]
    info = evidence["stellar_consistency"]
    chi = dot(info["residual"], info["residual"])
    df = len(info["residual"]) - info["rank"]
    check("Stellar-corrected consistency", chi, ref["chi2"])
    require(df == ref["dof"], "Stellar consistency rank")
    probability("Stellar-corrected p", chi_survival(chi, df), ref["p"])
    require(
        EmpiricalDistribution(info["null"]).tail(chi) == ref["empirical_p"],
        "Stellar consistency blank tail",
    )


def slices(visits, qc, values):
    groups = {}
    start = 0
    for v in visits:
        end = start + len(qc[v]["bins"])
        groups[v] = values[start:end]
        start = end
    require(start == len(values), "Channel row count")
    return groups


def band_stats(visits, qc, info, shapes, j, field="depth"):
    contributions = {}
    for v in visits:
        bins = qc[v]["bins"]
        y = [b[field] for b in bins]
        shape = [r[j] for r in shapes[v]]
        pair = []
        for null in ("flat", "stellar"):
            kernel = [r[j] for r in info[v][null]]
            pair.append((dot(y, kernel), max(0.0, dot(shape, kernel)), kernel))
        contributions[v] = pair
    return contributions


def totals(stats, h):
    return (
        sum(pair[h][0] for pair in stats.values()),
        sum(pair[h][1] for pair in stats.values()),
    )


def gates(s, b):
    best = min((s["models"][k] for k in ("H2", "H3")), key=lambda m: m["bic"])
    h0, h1 = (s["models"][k] for k in ("H0", "H1"))
    return {
        "both_local_4sigma": min(b["z_H0"], b["z_H1"]) >= 4,
        "sweep_family_4sigma": b["sweep_family_p"] <= 0.5 * math.erfc(4 / math.sqrt(2)),
        "same_peak_two_visits": b["common_peak_repeats"],
        "leave_one_out": bool(b["loo_z"]) and min(b["loo_z"].values()) >= 2,
        "band_consistency": b["consistency_p"] is not None
        and b["consistency_p"] >= 0.01,
        "spectral_consistency": max(
            s["consistency"]["p"], s["stellar_corrected_consistency"]["empirical_p"]
        )
        >= 0.01,
        "physical_model": best["bic"] + 10 <= min(h0["bic"], h1["bic"])
        and best["optimizer"]["converged"]
        and h1["optimizer"]["converged"]
        and (best["p_gof"] or 0) >= 0.001,
        "negative_controls": min(c["empirical_p"] for c in s["controls"].values())
        >= 0.01
        and max(abs(b["mock_z"]), abs(b["odd_even_z"])) < 3,
        "limb_and_baseline": min(b["z_uniform_ld"], b["z_alternate_baseline"]) >= 3,
    }


def verify_bands(s, qc, evidence, cov, sorted_blanks):
    keys = evidence["template_order"]
    visits = s["visits"]
    shapes = slices(visits, qc, evidence["shapes"])
    stats = {
        k: band_stats(visits, qc, evidence["visits"], shapes, keys.index(k))
        for k in s["bands"]
    }
    fisher = {}

    def cross(a, b):
        if (a, b) not in fisher:
            i = keys.index(a)
            fisher[a, b] = sum(
                dot([r[i] for r in shapes[v]], stats[b][v][1][2]) for v in visits
            )
        return fisher[a, b]

    for k, b in s["bands"].items():
        values = stats[k]
        flat_num, flat_info = totals(values, 0)
        num, power = totals(values, 1)
        err = 1 / math.sqrt(power)
        amp, z = num / power, num * err
        check(k + " contrast", amp, b["amplitude_ppm"])
        check(k + " error", err, b["error_ppm"])
        check(k + " flat", flat_num / math.sqrt(flat_info), b["z_H0"])
        check(k + " stellar", z, b["z_H1"])
        largest = max(pair[1][1] for pair in values.values())
        good = [
            v for v, pair in values.items() if pair[1][1] > max(1e-12, 0.002 * largest)
        ]
        require(
            set(good) == set(b["visit_z"]) and len(good) == b["informative_visits"],
            k + " informative visits",
        )
        positive_peaks = []
        chi = 0.0
        for v in good:
            n, w, _ = values[v][1]
            a, se = n / w, 1 / math.sqrt(w)
            ref_a, ref_se = b["visit_amplitude_and_sigma_ppm"][v]
            check(k + v + " peak", a, ref_a)
            check(k + v + " error", se, ref_se)
            check(k + v + " score", n * se, b["visit_z"][v])
            if n * se >= 2:
                positive_peaks.append(
                    {
                        bin_["wave"]
                        for bin_, row in zip(qc[v]["bins"], shapes[v])
                        if row[keys.index(k)] >= 0.45
                    }
                )
            chi += (a - amp) ** 2 * w
        require(b["visits_above_2"] == len(positive_peaks), k + " repeated visits")
        require(
            any(
                left & right
                for i, left in enumerate(positive_peaks)
                for right in positive_peaks[:i]
            )
            == b["common_peak_repeats"],
            k + " repeated channels",
        )
        check(k + " band consistency", chi, b["consistency_chi2"])
        require(len(good) - 1 == b["consistency_dof"], k + " consistency dof")
        if len(good) > 1:
            probability(
                k + " consistency p",
                chi_survival(chi, len(good) - 1),
                b["consistency_p"],
            )
        for v, expected in b["loo_z"].items():
            reduced_num, reduced_power = evidence["omit_one"][v]["bands"][k]
            check(k + v + " omitted", reduced_num / math.sqrt(reduced_power), expected)
        for field, label in (
            ("uniform_ld_depth", "z_uniform_ld"),
            ("alternate_baseline_depth", "z_alternate_baseline"),
        ):
            n = sum(
                dot([r[field] for r in qc[v]["bins"]], values[v][1][2]) for v in visits
            )
            check(k + " " + label, n * err, b[label])
        for suff, label in (("_1", "mock_z"), ("_2", "odd_even_z")):
            numer = var = 0
            for v in visits:
                kernel = values[v][1][2]
                y = [
                    r["mock"] if suff == "_1" else r["odd"] - r["even"]
                    for r in qc[v]["bins"]
                ]
                numer += dot(y, kernel)
                var += quadratic(kernel, cov[v + suff])
            check(k + " " + label, numer / math.sqrt(var), b[label])
        group = lambda key: (
            "long" if key.partition(".")[2] in ("3.3", "4.3") else key.partition(".")[2]
        )
        competing = [
            other
            for other in keys
            if other in stats
            and other.partition(".")[0] != k.partition(".")[0]
            and group(other) == group(k)
        ]
        require(competing == b["competing_templates"], k + " competing template list")
        coef = evidence["conditional_projection"][k]
        info = cross(k, k) - dot(coef, [cross(other, k) for other in competing])
        partial = num - dot(coef, [totals(stats[other], 1)[0] for other in competing])
        check(
            k + " independent information",
            max(0, info / cross(k, k)),
            b["conditional_information_fraction"],
            3e-8,
        )
        if info > max(1e-12, 1e-7 * cross(k, k)):
            check(
                k + " conditional score",
                partial / math.sqrt(info),
                b["conditional_molecule_z"],
                2e-5,
            )
        else:
            require(
                b["conditional_molecule_z"] is None, k + " template identifiability"
            )
        dist = EmpiricalDistribution(evidence["distributions"][k])
        q05 = dist.quantile(0.05)
        p = dist.tail(z)
        if k in CARBON:
            require(empirical(sorted_blanks[k], z) == p, k + " full blank tail")
            check(k + " blank quantile", percentile(sorted_blanks[k], 0.05), q05, 1e-13)
        check(
            k + " 95% limit", max(0, amp) + max(1.644854, -q05) * err, b["upper95_ppm"]
        )
        require(
            p == b["one_sided_p"]
            and empirical(sorted_blanks["target_max_z"], z) == b["target_family_p"]
            and sorted_blanks["sweep_max_z"].tail(z) == b["sweep_family_p"],
            k + " empirical tails",
        )
        require(
            gates(s, b) == b["gates"] and not all(b["gates"].values()),
            k + " detection criteria",
        )
    for k, b in s["precision_from_2026_releases"].items():
        per_visit = s["bands"][k]["visit_amplitude_and_sigma_ppm"]
        early = [
            1 / e**2 for v, (_, e) in per_visit.items() if qc[v]["release"][:4] < "2026"
        ]
        new = [
            1 / e**2
            for v, (_, e) in per_visit.items()
            if qc[v]["release"][:4] == "2026"
        ]
        require(
            len(early) == b["earlier_contributing"]
            and len(new) == b["new_contributing"],
            k + " visit counts by year",
        )
        if early:
            check(
                k + " precision gain",
                math.sqrt(1 + sum(new) / sum(early)),
                b["precision_factor"],
            )
        else:
            require(b["precision_factor"] is None, k + " first coverage")
    return stats


def integer_mask(value):
    raw = zlib.decompress(base64.b64decode(value, validate=True))
    require(len(raw) * 8 == TRIALS, "Trial bit count")
    return int.from_bytes(raw, "big")


def verify_injections(s, evidence, stats, blanks):
    print("\nCarbon band     95% limit     blank hits*        100 ppm hits*")
    zero, at100 = {}, {}
    for row in s["injections"]:
        k, amp = row["template"], row["ppm"]
        inp = evidence["injections"][k][str(int(amp))]
        data = stats[k]
        power = totals(data, 1)[1]
        response = sum(
            dot(inp["injected_channel_ppm"][v], data[v][1][2]) for v in s["visits"]
        )
        dist = EmpiricalDistribution(evidence["distributions"][k])
        check(
            k + " median recovered",
            dist.quantile(0.5) / math.sqrt(power) + response / power,
            row["median_recovered_ppm"],
        )
        flat = integer_mask(inp["flat_at_four"])
        stellar = integer_mask(inp["stellar_at_four"])
        if k in CARBON:
            # Reclassify every stellar-profiled trial using the unrounded signed blank score.
            bytes_ = bytearray(TRIALS // 8)
            offset = response / math.sqrt(power)
            for i, z in enumerate(blanks[k]):
                if z + offset >= 4:
                    bytes_[i // 8] |= 1 << (7 - i % 8)
            require(
                int.from_bytes(bytes_, "big") == stellar,
                k + " individual stacked trial scores",
            )
        require(
            set(inp["visits_at_two"]) == set(s["bands"][k]["visit_z"]),
            k + " repeat coverage",
        )
        at_least_one = at_least_two = 0
        for encoded in inp["visits_at_two"].values():
            visit = integer_mask(encoded)
            at_least_two |= at_least_one & visit
            at_least_one |= visit
        local = flat & stellar
        repeat = local & at_least_two
        a, b = local.bit_count(), repeat.bit_count()
        require(
            row["trials"] == TRIALS
            and (a, b) == (row["local_hits"], row["two_visit_hits"]),
            k + " injection counts",
        )
        require(
            a / TRIALS == row["local_fraction"]
            and b / TRIALS == row["repeat_fraction"],
            k + " completeness",
        )
        for x, y in zip(wilson(b, TRIALS), row["repeat_wilson95"]):
            check(k + " Wilson interval", x, y, 1e-14)
        if k in CARBON and amp in (0, 100):
            (zero if amp == 0 else at100)[k] = (local, repeat)
    for k in CARBON:
        a, b = (m.bit_count() for m in zero[k])
        c, d = (m.bit_count() for m in at100[k])
        print(
            f"{k:12s} {s['bands'][k]['upper95_ppm']:8.1f} ppm {a:6d} / {b:<5d}     {c:6d} / {d:<6d}"
        )
    either = (zero[CARBON[0]][1] | zero[CARBON[1]][1]).bit_count()
    print(
        f"* Full-stack / two-visit criterion, each out of {TRIALS:,}. Either-band two-visit blanks: {either}."
    )
    return either


def paired(s, qc, evidence, factors, sweep):
    ref = s["paired_b_reference"]
    vs = [v for v in s["visits"] if v + "_3" in factors]
    require(len(vs) == ref.get("n_pairs", 0), "Paired visit count")
    if not vs:
        return
    info = evidence["paired"]
    require(set(vs) == set(info["visits"]), "Paired evidence inventory")
    sh = slices(vs, qc, info["shapes"])
    flat, df = shared_spectrum(vs, qc, factors, "ratio_depth", "_3", ref)
    check("Paired flat chi2", flat, ref["flat_chi2"])
    require(df == ref["flat_dof"], "Paired flat dof")
    probability("Paired flat p", chi_survival(flat, df), ref["flat_p"])
    require(
        EmpiricalDistribution(info["flat_null"]).tail(flat) == ref["flat_empirical_p"],
        "Paired flat blank tail",
    )
    for j, k in enumerate(info["keys"]):
        band = ref["bands"][k]
        vals = band_stats(vs, qc, info["visits"], sh, j, "ratio_depth")
        num, power = totals(vals, 1)
        n0, p0 = totals(vals, 0)
        z = num / math.sqrt(power)
        for label, value in (
            ("z_flat", n0 / math.sqrt(p0)),
            ("z_residual_stellar", z),
            ("amplitude_ppm", num / power),
            ("sigma_ppm", 1 / math.sqrt(power)),
        ):
            check("Paired " + k + " " + label, value, band[label])
        require(
            EmpiricalDistribution(info["nulls"][k]).tail(z) == band["one_sided_p"]
            and sweep.tail(z) == band["sweep_family_p"],
            k + " paired blank exceedances",
        )
        n_rep = 0
        for v in vs:
            n, w, _ = vals[v][1]
            check("Paired " + v, n / math.sqrt(w), band["visit_z"][v])
            n_rep += n / math.sqrt(w) >= 2
            check(
                "Paired omitted " + v,
                (num - n) / math.sqrt(power - w),
                band["loo_z_at_joint_temperatures"][v],
            )
        require(n_rep == band["visits_above_2"], k + " paired repeat count")
        print(
            f"{len(vs)} e/b pairs, {k}: {num / power:+.2f} +/- {1 / math.sqrt(power):.2f} ppm ({z:+.3f} sigma)"
        )
    ref_color = ref["common_color_after_stellar"]
    waves = sorted({r["wave"] for v in vs for r in qc[v]["bins"]})
    total = positive = 0
    for v in vs:
        datum = info["visits"][v]
        rows = qc[v]["bins"]
        kernels = datum["color_kernel"]
        score = [dot([r["ratio_depth"] for r in rows], col) for col in zip(*kernels)]
        total += dot(info["shared_color_fit"], score)
        pred = datum["omitted_color_fit"]
        channel = [pred[waves.index(r["wave"])] for r in rows]
        delta = 2 * dot(score, pred) - dot(channel, [dot(row, pred) for row in kernels])
        check(
            "Held-out color prediction " + v,
            delta,
            ref_color["held_out_delta_chi2"][v],
            2e-6,
        )
        positive += delta > 0
    check("Shared color delta chi2", total, ref_color["delta_chi2"])
    require(
        positive == ref_color["positive_held_out"]
        and info["color_rank"] == ref_color["color_rank"],
        "Shared color rank or predictions",
    )
    require(
        EmpiricalDistribution(info["color_null"]).tail(total)
        == ref_color["empirical_p"],
        "Paired shared color blank tail",
    )


def main():
    check_files()
    s = read_json(next(DATA.glob("*_summary.json")).name)
    ma = read_json("mast_manifest.json")
    qc = read_json("visit_qc.json.gz")
    evidence = read_json("control_inputs.json.gz")
    triage = validate_inventory(s, qc, ma, by_visit(table("transmission_spectra.csv")))
    cov = numeric_arrays("covariance.npz")
    factors = {k: cholesky(mat) for k, mat in cov.items()}
    print(
        f"{s['target']} | {len(qc)} visits | {len(s['bands'])} primary templates | v1.0.0"
    )
    score_omission = score_models(s, qc, factors)
    for omit, ref in s["leave_one_out_stellar"].items():
        inp = evidence["omit_one"][omit]
        vs = [v for v in s["visits"] if v != omit]
        chi = score_omission(vs, inp["prediction"])
        k = len(inp["parameters"]) + sum(
            len({b["detector"] for b in qc[v]["bins"]}) for v in vs
        )
        check(omit + " H1 leave-one-out chi2", chi, ref["H1_chi2"])
        check(
            omit + " H1 leave-one-out BIC",
            chi + k * math.log(len(inp["prediction"])),
            ref["H1_bic"],
        )
        require(
            inp["parameters"][:2] == ref["temperatures_K"],
            omit + " stellar temperatures",
        )
    shared_spectrum(s["visits"], qc, factors, "depth", "_0", s["consistency"])
    controls(s, evidence, qc, factors)
    blanks = numeric_arrays("blank_trials.npz")
    require(
        set(blanks) == {"target_max_z", *CARBON}
        and all(len(a) == TRIALS for a in blanks.values()),
        "Held-out blank count",
    )
    require(
        all(
            mx >= max(methane, carbon)
            for mx, methane, carbon in zip(
                blanks["target_max_z"], blanks[CARBON[0]], blanks[CARBON[1]]
            )
        ),
        "Target maxima below a band score",
    )
    ordered = {k: sorted(v) for k, v in blanks.items()}
    ordered["sweep_max_z"] = EmpiricalDistribution(evidence["sweep_distribution"])
    for q, value in ma["calibration"]["sweep_max_z_quantiles"].items():
        check(
            "Sweep blank percentile",
            ordered["sweep_max_z"].quantile(float(q)),
            value,
            1e-13,
        )
    require(
        1 / (TRIALS + 1) == ma["calibration"]["minimum_empirical_p"],
        "Finite-trial floor",
    )
    stats = verify_bands(s, qc, evidence, cov, ordered)
    paired(s, qc, evidence, factors, ordered["sweep_max_z"])
    verify_injections(s, evidence, stats, blanks)
    target_triggers = TRIALS - bisect.bisect_left(ordered["target_max_z"], 4.0)
    sweep_triggers = round(ordered["sweep_max_z"].tail(4.0) * (TRIALS + 1)) - 1
    print(
        f"One or more stellar-profiled templates at 4 sigma in blank noise: {target_triggers} target trials, {sweep_triggers} whole-survey trials out of {TRIALS:,}."
    )
    differences = [
        [
            abs(b["injected_refit_minus_kernel_ppm"][i])
            for q in qc.values()
            for b in q["bins"]
        ]
        for i in (0, 1)
    ]
    for ppm, errors in zip((100, 200), differences):
        print(
            f"Nonlinear {ppm} ppm channel refits, median |refit - kernel| {statistics.median(errors):.3f} ppm, maximum {max(errors):.3f} ppm."
        )
    rank = lambda k: min(s["bands"][k]["z_H0"], s["bands"][k]["z_H1"])
    lead = max(
        (k for k in s["bands"] if s["bands"][k]["informative_visits"] >= 2), key=rank
    )
    require(
        max(s["bands"], key=rank) == s["highest_local"]
        and lead == s["highest_repeat_covered"]
        and lead == triage["highest_repeat_covered_or_local"],
        "Ranked templates",
    )
    print(
        f"PASS: {len(s['models'])} joint models, {len(qc)} omission fits, {len(s['injections'])} injection levels, all blank tails and detection gates."
    )


if __name__ == "__main__":
    try:
        main()
    except (ValueError, KeyError, OSError, ArithmeticError, StopIteration) as error:
        sys.exit(f"Verification failed: {error}")
