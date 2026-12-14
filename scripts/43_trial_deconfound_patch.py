"""Stage 8 Patch 2: Explore confounding in the ClinicalTrials.gov audit by separating
cytotoxic/IMiD co-essentiality flags, deduplicating regimens, and checking phase balance.
"""

from pathlib import Path
import pandas as pd
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parents[1]
IN_CSV = ROOT / "results/tables/r4/audit/trial_ledger.csv"
OUT = ROOT / "results/tables/r4_patch"
FLAGS = ["any_flag", "coessential", "T", "tumor"]


def run_fisher(cases_df, ctrl_df, col, label):
    c = cases_df.dropna(subset=[col])
    p = ctrl_df.dropna(subset=[col])
    a, n = int(c[col].sum()), len(c)
    b, m = int(p[col].sum()), len(p)
    if n == 0 or m == 0:
        return dict(
            subset=label, flag=col, cases=f"{a}/{n}", controls=f"{b}/{m}", or_val=None, p_two_sided=None
        )
    odds, pval = fisher_exact([[a, n - a], [b, m - b]], alternative="two-sided")
    return dict(
        subset=label,
        flag=col,
        cases=f"{a}/{n} ({a / n:.1%})",
        controls=f"{b}/{m} ({b / m:.1%})",
        or_val=round(float(odds), 3) if pd.notna(odds) else None,
        p_two_sided=round(float(pval), 4),
    )


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(IN_CSV, dtype=dict.fromkeys(FLAGS, "boolean"))
    mapped = df[df.n_target.gt(0)].copy()

    phase_tab = pd.crosstab(mapped["outcome"], mapped["phase"], margins=True)
    phase_tab.to_csv(OUT / "trial_phase_imbalance.csv")
    print("=== 临床试验审计的分期分布（可映射试验）===")
    print(phase_tab.to_string())

    safety = mapped[mapped.outcome.isin(["safety", "toxicity"])]
    tox_only = mapped[mapped.outcome.eq("toxicity")]
    pos = mapped[mapped.outcome.eq("positive")]

    # Deduplicate complete regimens within each outcome group. Do not
    # assign a combination-level flag to each individual drug.
    if mapped.partners.isna().any() or mapped.nct.duplicated().any():
        raise ValueError("Missing partner or duplicated NCT ID")
    if mapped.groupby("partners")[FLAGS].nunique(dropna=False).gt(1).any().any():
        raise ValueError("Conflicting flags within a regimen")

    def targeted(group):
        return group[group.modality.eq("targeted")].drop_duplicates("partners")

    t_saf, t_tox, t_pos = map(targeted, (safety, tox_only, pos))
    phase3 = mapped[mapped.phase.eq("PHASE3")]
    shared = set(t_tox.partners) & set(t_pos.partners)
    comparisons = [
        ("1_原始全集(含化疗与IMiD)", safety, pos),
        ("2_组内按联用方案去重", safety.drop_duplicates("partners"), pos.drop_duplicates("partners")),
        ("3_靶向方案去重(广义安全)", t_saf, t_pos),
        ("4_靶向方案去重(明确毒性)", t_tox, t_pos),
        (
            "5_III期靶向方案去重(广义安全)",
            targeted(phase3[phase3.outcome.isin(["safety", "toxicity"])]),
            targeted(phase3[phase3.outcome.eq("positive")]),
        ),
        (
            "6_靶向方案去重且排除两组共有方案(明确毒性)",
            t_tox[~t_tox.partners.isin(shared)],
            t_pos[~t_pos.partners.isin(shared)],
        ),
    ]
    rows = [
        run_fisher(cases, controls, flag, label) for label, cases, controls in comparisons for flag in FLAGS
    ]
    safety.groupby("modality").agg(
        trials=("nct", "size"), regimens=("partners", "nunique"), **{flag: (flag, "sum") for flag in FLAGS}
    ).to_csv(OUT / "trial_safety_by_modality.csv")

    res = pd.DataFrame(rows)
    res["status"] = res.p_two_sided.isna().map({True: "不可估计（空组）", False: "探索性比较"})
    res.to_csv(OUT / "trial_deconfounded_audit.csv", index=False, encoding="utf-8-sig")
    print("\n=== 分层与方案去重敏感性分析（探索性） ===")
    print(res.to_string(index=False))


if __name__ == "__main__":
    main()
