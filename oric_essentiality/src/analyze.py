"""H-D2: is essentiality enriched near oriC?

Null hypothesis
  Essentiality is uniform with respect to normalised replichore distance
  from oriC. Formally: beta(distance) = 0 in a logistic model.

Model
  essential ~ norm_oric_distance + log10(length_bp) + gc3

  norm_oric_distance runs 0 (at oriC) to 1 (at the antipodal terminus), so the
  coefficient is interpretable as the change in log-odds across a full
  replichore. Gene length and GC3 are controls: longer genes and
  highly-expressed genes (GC3 as a proxy) are independently associated with
  essentiality, and we want the positional effect net of both.

Controls run here
  1. Ribosomal proteins excluded   - the r-protein cluster sits near oriC and
                                     is almost entirely essential, so it alone
                                     could manufacture the effect.
  2. Label permutation             - the coefficient must vanish under a null
                                     with the same marginals.
  3. Each replichore separately    - a real dosage effect should appear on
                                     both arms, not just one.

Output
  results/hd2_model.txt
  results/hd2_essentiality_vs_distance.png
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.proportion import proportion_confint

ROOT = Path(__file__).resolve().parent.parent
GENES = ROOT / "data" / "processed" / "genes.csv"
RESULTS = ROOT / "results"

N_BINS = 10
N_PERMUTATIONS = 500
RNG_SEED = 20261223
PREDICTORS = ["norm_oric_distance", "log10_length", "gc3"]


def fit(frame: pd.DataFrame) -> sm.discrete.discrete_model.BinaryResultsWrapper | None:
    """Logistic fit; returns None if it will not converge."""
    design = sm.add_constant(frame[PREDICTORS], has_constant="add")
    try:
        return sm.Logit(frame["essential"], design).fit(disp=0, maxiter=200)
    except Exception as exc:  # separation, singularity
        print(f"  fit failed: {exc}", file=sys.stderr)
        return None


def describe(name: str, result, n: int, n_essential: int) -> list[str]:
    if result is None:
        return [f"{name}: FIT FAILED", ""]
    coef = result.params["norm_oric_distance"]
    se = result.bse["norm_oric_distance"]
    p = result.pvalues["norm_oric_distance"]
    lo, hi = result.conf_int().loc["norm_oric_distance"]
    # Negative coefficient = essentiality falls with distance from oriC.
    # Report the odds ratio per 10% of a replichore travelled OUTWARD.
    return [
        f"{name}",
        f"  n = {n}, essential = {n_essential} ({n_essential / n:.1%})",
        f"  beta(distance)      {coef:+.4f}  (SE {se:.4f})",
        f"  95% CI              [{lo:+.4f}, {hi:+.4f}]",
        f"  p                   {p:.3g}",
        f"  OR per +10% outward {np.exp(coef * 0.1):.4f}",
        f"  OR oriC -> terminus {np.exp(coef):.4f}",
        f"  pseudo R-squared    {result.prsquared:.4f}",
        "",
    ]


def main() -> None:
    if not GENES.exists():
        sys.exit(f"ERROR: missing {GENES}. Run build_dataset.py first.")

    raw = pd.read_csv(GENES)
    data = raw[raw["pec_class"].isin(["essential", "nonessential"])].copy()
    data["essential"] = (data["pec_class"] == "essential").astype(int)

    before = len(data)
    data = data.dropna(subset=["gc3"])
    dropped_gc3 = before - len(data)
    data["log10_length"] = np.log10(data["length_bp"])

    n, n_ess = len(data), int(data["essential"].sum())
    lines = [
        "H-D2: essentiality versus distance from oriC",
        "=" * 64,
        "",
        f"genes with a usable call     {n}",
        f"  essential                  {n_ess} ({n_ess / n:.1%})",
        f"  dropped, no clean GC3      {dropped_gc3}",
        "",
        "Model: essential ~ norm_oric_distance + log10(length) + gc3",
        "norm_oric_distance: 0 = at oriC, 1 = antipodal terminus",
        "",
        "-" * 64,
        "PRIMARY",
        "-" * 64,
        "",
    ]

    primary = fit(data)
    lines += describe("All protein-coding genes", primary, n, n_ess)

    if primary is not None:
        lines += ["  full coefficient table:", ""]
        lines += ["  " + ln for ln in str(primary.summary2().tables[1]).splitlines()]
        lines += [""]

    lines += ["-" * 64, "CONTROLS", "-" * 64, ""]

    # Control 1: drop ribosomal proteins.
    no_rp = data[data["is_ribosomal_protein"] == 0]
    lines += describe(
        "1. Ribosomal proteins excluded",
        fit(no_rp), len(no_rp), int(no_rp["essential"].sum()),
    )
    lines += [
        f"   (removed {int(data['is_ribosomal_protein'].sum())} r-protein genes, "
        f"{int(data.loc[data['is_ribosomal_protein'] == 1, 'essential'].sum())} of them essential)",
        "",
    ]

    # Control 2: permute the labels.
    if primary is not None:
        rng = np.random.default_rng(RNG_SEED)
        observed = primary.params["norm_oric_distance"]
        null_coefs = []
        shuffled = data.copy()
        for _ in range(N_PERMUTATIONS):
            shuffled["essential"] = rng.permutation(data["essential"].to_numpy())
            res = fit(shuffled)
            if res is not None:
                null_coefs.append(res.params["norm_oric_distance"])
        null = np.array(null_coefs)
        extreme = int(np.sum(np.abs(null) >= abs(observed)))
        emp_p = (extreme + 1) / (len(null) + 1)
        lines += [
            "2. Label permutation",
            f"   permutations            {len(null)}",
            f"   observed beta           {observed:+.4f}",
            f"   null beta mean (SD)     {null.mean():+.4f} ({null.std():.4f})",
            f"   |null| >= |observed|    {extreme}",
            f"   empirical p             {emp_p:.4g}",
            "",
        ]

    # Control 3: each replichore on its own.
    for arm in (1, -1):
        subset = data[data["replichore"] == arm]
        label = "clockwise" if arm == 1 else "counter-clockwise"
        lines += describe(
            f"3. Replichore {arm:+d} only ({label})",
            fit(subset), len(subset), int(subset["essential"].sum()),
        )

    # Binned rates, for the figure and the record.
    lines += ["-" * 64, "BINNED ESSENTIALITY RATE (Wilson 95% CI)", "-" * 64, ""]
    edges = np.linspace(0, 1, N_BINS + 1)
    data["bin"] = pd.cut(data["norm_oric_distance"], bins=edges,
                         include_lowest=True, labels=False)

    centres, rates, los, his = [], [], [], []
    for b in range(N_BINS):
        chunk = data[data["bin"] == b]
        if chunk.empty:
            continue
        k, total = int(chunk["essential"].sum()), len(chunk)
        rate = k / total
        lo, hi = proportion_confint(k, total, alpha=0.05, method="wilson")
        centres.append((edges[b] + edges[b + 1]) / 2)
        rates.append(rate)
        los.append(lo)
        his.append(hi)
        lines.append(
            f"  {edges[b]:.1f}-{edges[b + 1]:.1f}   n={total:4d}  essential={k:3d}  "
            f"{rate:6.2%}   [{lo:.2%}, {hi:.2%}]"
        )

    # Is a straight line the right shape? The binned rates suggest it is not.
    lines += ["", "-" * 64, "SHAPE: IS THE TREND MONOTONE?", "-" * 64, ""]
    if primary is not None:
        shaped = data.copy()
        shaped["d2"] = shaped["norm_oric_distance"] ** 2
        shaped["d3"] = shaped["norm_oric_distance"] ** 3

        from scipy import stats as sps

        def fit_terms(terms: list[str]):
            design = sm.add_constant(shaped[terms], has_constant="add")
            try:
                return sm.Logit(shaped["essential"], design).fit(disp=0, maxiter=200)
            except Exception:
                return None

        base = PREDICTORS
        models = {
            "linear": fit_terms(base),
            "quadratic": fit_terms(base + ["d2"]),
            "cubic": fit_terms(base + ["d2", "d3"]),
        }
        for name, res in models.items():
            if res is not None:
                lines.append(f"  {name:10s} log-likelihood {res.llf:11.4f}   AIC {res.aic:10.3f}")
        lines.append("")

        for richer, simpler, ddf in (("quadratic", "linear", 1), ("cubic", "quadratic", 1)):
            a, b = models.get(richer), models.get(simpler)
            if a is None or b is None:
                continue
            lr = 2 * (a.llf - b.llf)
            p_lr = sps.chi2.sf(lr, ddf)
            verdict = "significant" if p_lr < 0.05 else "not significant"
            lines.append(f"  LR test {richer} vs {simpler}: chi2 = {lr:.3f}, df = {ddf}, "
                         f"p = {p_lr:.4g}  ({verdict})")
        lines += [
            "",
            "  The binned rates peak at 0.2-0.4 rather than at oriC itself, so a",
            "  straight line is a questionable summary. If the higher-order terms",
            "  are significant, the linear beta describes an overall gradient, NOT",
            "  a monotone decline, and must not be reported as the latter.",
            "",
        ]

    lines += [
        "",
        "-" * 64,
        "INTERPRETATION",
        "-" * 64,
        "",
        "A negative beta(distance) supports H-D2: essentiality declines moving",
        "from oriC toward the terminus. The hypothesis is NOT supported if the",
        "coefficient is indistinguishable from zero, if it survives only with",
        "ribosomal proteins included, or if it appears on one replichore only.",
        "",
        "This is an association in a single strain under the conditions PEC's",
        "source experiments used. Gene dosage is one candidate explanation among",
        "several; essential genes also cluster near oriC for reasons of operon",
        "organisation and expression level, which this design cannot separate.",
    ]

    report = "\n".join(lines)
    print(report)
    RESULTS.mkdir(parents=True, exist_ok=True)
    (RESULTS / "hd2_model.txt").write_text(report + "\n", encoding="utf-8")

    fig, ax = plt.subplots(figsize=(8, 5))
    centres = np.array(centres)
    rates = np.array(rates)
    yerr = np.vstack([rates - np.array(los), np.array(his) - rates])
    ax.errorbar(centres, rates * 100, yerr=yerr * 100, fmt="o", color="#1f4e79",
                capsize=3, lw=1.2, markersize=5, label="observed rate (95% CI)")

    if primary is not None:
        grid = np.linspace(0, 1, 200)
        design = pd.DataFrame({
            "const": 1.0,
            "norm_oric_distance": grid,
            "log10_length": data["log10_length"].median(),
            "gc3": data["gc3"].median(),
        })
        ax.plot(grid, primary.predict(design) * 100, color="#c0392b", lw=1.8,
                label="fitted (length and GC3 at median)")

    ax.axhline(n_ess / n * 100, color="grey", ls="--", lw=0.8,
               label=f"genome-wide rate ({n_ess / n:.1%})")
    ax.set_xlabel("normalised replichore distance from oriC  (0 = oriC, 1 = terminus)")
    ax.set_ylabel("essential genes (%)")
    ax.set_title("H-D2: essentiality versus distance from the replication origin")
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RESULTS / "hd2_essentiality_vs_distance.png", dpi=150)
    print(f"\nWrote {RESULTS / 'hd2_essentiality_vs_distance.png'}")


if __name__ == "__main__":
    main()
