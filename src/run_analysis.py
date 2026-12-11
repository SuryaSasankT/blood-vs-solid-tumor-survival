"""Classify cases with SQL, then run survival analyses: Kaplan-Meier, calibration to SEER, Cox, and propensity matching.

Run from the project root (after src/generate_registry.py):
    python src/run_analysis.py
"""
import base64
import os
import re
from pathlib import Path

import duckdb
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import logrank_test
from sklearn.linear_model import LogisticRegression

ROOT = Path(__file__).resolve().parents[1]
OUT, CHARTS, TABLES = ROOT / "outputs", ROOT / "outputs/charts", ROOT / "outputs/tables"
STAGE_COLORS = {"Localized": "#2F9E77", "Regional": "#2E6DB4", "Distant": "#B4436C", "Unknown": "#8C8C8C",
                "Stage I": "#2F9E77", "Stage II": "#2E6DB4", "Stage III": "#D9822B", "Stage IV": "#B4436C"}
CHEMO_TRUE_HR = 0.75


def named_queries(path):
    blocks = re.split(r"^-- name: (\w+)\s*$", Path(path).read_text(), flags=re.M)
    return {blocks[i]: blocks[i + 1] for i in range(1, len(blocks), 2)}


def km_at(df, event, years=5):
    kmf = KaplanMeierFitter().fit(df.survival_years, df[event])
    return float(kmf.survival_function_at_times(years).iloc[0])


def style(ax, title):
    ax.set_title(title, loc="left", fontsize=11, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=0.3)
    ax.set_xlim(0, 8)
    ax.set_ylim(0, 1.02)
    ax.set_xlabel("Years since diagnosis")


def save(fig, name):
    p = CHARTS / f"{name}.png"
    fig.tight_layout()
    fig.savefig(p, dpi=150)
    plt.close(fig)
    return p


def smd(a, b):
    return (a.mean() - b.mean()) / np.sqrt((a.var() + b.var()) / 2)


def main():
    CHARTS.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    os.chdir(ROOT)
    con = duckdb.connect()
    con.execute(Path("sql/01_classify.sql").read_text())
    dq = con.execute("SELECT * FROM dq").df()
    dq.to_csv(TABLES / "data_quality_checks.csv", index=False)
    assert dq.failures.sum() == 0, dq
    for name, sql in named_queries("sql/02_summary.sql").items():
        con.execute(sql).df().to_csv(TABLES / f"{name}.csv", index=False)
    cases = con.execute("SELECT * FROM cases").df()
    charts = {}

    # 1. Calibration: 5-year cancer-specific (net) survival vs SEER 5-year relative survival
    bench = pd.read_csv("data/reference/seer_benchmarks.csv")
    rows = []
    for r in bench.itertuples():
        sub = cases[cases.cancer == r.cancer] if r.stage == "All" else cases[(cases.cancer == r.cancer) & (cases.stage == r.stage)]
        rows.append(dict(cancer=r.cancer, stage=r.stage, cases=len(sub), seer_relative_5yr=r.seer_5yr_relative_survival_pct / 100,
                         synthetic_net_5yr=km_at(sub, "death_cancer"), synthetic_overall_5yr=km_at(sub, "death_any_cause")))
    cal = pd.DataFrame(rows)
    cal["difference"] = cal.synthetic_net_5yr - cal.seer_relative_5yr
    cal.to_csv(TABLES / "calibration_vs_seer.csv", index=False)
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(cal.seer_relative_5yr * 100, cal.synthetic_net_5yr * 100, color="#2E6DB4", s=np.clip(cal.cases / 20, 15, 200), alpha=0.8)
    ax.plot([0, 100], [0, 100], color="#999", lw=0.8)
    ax.set_xlabel("SEER 5-year relative survival (%)")
    ax.set_ylabel("Synthetic 5-year cancer-specific survival (%)")
    ax.set_title("Calibration to SEER benchmarks", loc="left", fontsize=11, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(alpha=0.3)
    charts["calibration"] = save(fig, "calibration_vs_seer")

    # 2. Overall survival by stage for each solid tumor
    solid = ["Breast (female)", "Lung and bronchus", "Prostate", "Colorectal"]
    fig, axes = plt.subplots(2, 2, figsize=(10, 7.5), sharex=True, sharey=True)
    for ax, c in zip(axes.flat, solid):
        sub = cases[cases.cancer == c]
        for s in ["Localized", "Regional", "Distant", "Unknown"]:
            g = sub[sub.stage == s]
            KaplanMeierFitter().fit(g.survival_years, g.death_any_cause, label=f"{s} (n={len(g):,})").plot_survival_function(
                ax=ax, ci_show=False, color=STAGE_COLORS[s])
        style(ax, c)
        ax.legend(frameon=False, fontsize=8)
    charts["solid_by_stage"] = save(fig, "solid_overall_survival_by_stage")

    # 3. Blood cancers vs solid tumors, by lineage, and DLBCL by Ann Arbor stage
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    for lin, color in [("Solid", "#D9822B"), ("Lymphoid", "#2E6DB4"), ("Myeloid", "#7FA9DC")]:
        g = cases[cases.lineage == lin]
        KaplanMeierFitter().fit(g.survival_years, g.death_any_cause, label=f"{lin} (n={len(g):,})").plot_survival_function(
            ax=axes[0], ci_show=False, color=color)
    style(axes[0], "Overall survival: solid tumors vs. blood cancer lineages")
    axes[0].legend(frameon=False, fontsize=8)
    d = cases[cases.cancer == "DLBCL"]
    for s in ["Stage I", "Stage II", "Stage III", "Stage IV", "Unknown"]:
        g = d[d.stage == s]
        KaplanMeierFitter().fit(g.survival_years, g.death_any_cause, label=f"{s} (n={len(g):,})").plot_survival_function(
            ax=axes[1], ci_show=False, color=STAGE_COLORS[s])
    style(axes[1], "DLBCL overall survival by Ann Arbor stage")
    axes[1].legend(frameon=False, fontsize=8)
    charts["heme"] = save(fig, "blood_vs_solid_survival")

    lr = logrank_test(cases[cases.lineage == "Lymphoid"].survival_years, cases[cases.lineage == "Myeloid"].survival_years,
                      cases[cases.lineage == "Lymphoid"].death_any_cause, cases[cases.lineage == "Myeloid"].death_any_cause)

    # 4. Cox model: all-cause mortality in solid tumors with known stage
    cx = cases[(cases.cancer_group == "Solid tumor") & (cases.stage != "Unknown")].copy()
    cx["age_per_10y"] = cx.age_at_dx / 10
    cx["male"] = (cx.sex == "Male").astype(int)
    X = pd.get_dummies(cx[["survival_years", "death_any_cause", "age_per_10y", "male", "stage", "cancer"]],
                       columns=["stage", "cancer"], dtype=int)
    X = X.drop(columns=["stage_Localized", "cancer_Breast (female)"])
    cph = CoxPHFitter().fit(X, "survival_years", "death_any_cause")
    cox = cph.summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%", "p"]].rename(
        columns={"exp(coef)": "hazard_ratio", "exp(coef) lower 95%": "ci_low", "exp(coef) upper 95%": "ci_high"})
    cox.to_csv(TABLES / "cox_all_cause_solid.csv")

    # 5. Propensity score matching: chemotherapy in regional breast cancer
    rb = cases[(cases.cancer == "Breast (female)") & (cases.stage == "Regional")].copy()
    rb["treated"] = (rb.chemotherapy == "Yes").astype(int)
    covars = ["age_at_dx", "year_of_dx"]
    ps_model = LogisticRegression(max_iter=1000).fit(rb[covars], rb.treated)
    rb["ps"] = ps_model.predict_proba(rb[covars])[:, 1]
    rb["logit_ps"] = np.log(rb.ps / (1 - rb.ps))
    caliper = 0.2 * rb.logit_ps.std()
    treated = rb[rb.treated == 1].sample(frac=1, random_state=1)
    controls = rb[rb.treated == 0].copy()
    pairs = []
    available = controls.logit_ps.to_dict()
    for idx, lp in treated.logit_ps.items():
        if not available:
            break
        cid = min(available, key=lambda k: abs(available[k] - lp))
        if abs(available[cid] - lp) <= caliper:
            pairs += [idx, cid]
            del available[cid]
    matched = rb.loc[pairs]

    def hr(df, event, adjust=None):
        cols = ["survival_years", event, "treated"] + (adjust or [])
        return CoxPHFitter().fit(df[cols], "survival_years", event).summary.loc["treated"]

    est = []
    for label, df, adj in [("Unadjusted (all patients)", rb, None), ("Adjusted for age and year", rb, covars),
                           ("Propensity matched", matched, None)]:
        for ev, evname in [("death_any_cause", "All-cause death"), ("death_cancer", "Cancer death")]:
            s = hr(df, ev, adj)
            est.append(dict(method=label, outcome=evname, n=len(df), hazard_ratio=s["exp(coef)"],
                            ci_low=s["exp(coef) lower 95%"], ci_high=s["exp(coef) upper 95%"]))
    est = pd.DataFrame(est)
    est.to_csv(TABLES / "chemo_effect_estimates.csv", index=False)
    bal = pd.DataFrame([dict(covariate=c, smd_before=smd(rb[rb.treated == 1][c], rb[rb.treated == 0][c]),
                             smd_after=smd(matched[matched.treated == 1][c], matched[matched.treated == 0][c])) for c in covars])
    bal.to_csv(TABLES / "psm_balance.csv", index=False)

    fig, ax = plt.subplots(figsize=(9, 3.8))
    e = est[est.outcome == "Cancer death"].reset_index(drop=True)
    e2 = est[est.outcome == "All-cause death"].reset_index(drop=True)
    y = np.arange(len(e))
    ax.errorbar(e2.hazard_ratio, y + 0.15, xerr=[e2.hazard_ratio - e2.ci_low, e2.ci_high - e2.hazard_ratio], fmt="o", color="#8C8C8C", label="All-cause death")
    ax.errorbar(e.hazard_ratio, y - 0.15, xerr=[e.hazard_ratio - e.ci_low, e.ci_high - e.hazard_ratio], fmt="o", color="#2E6DB4", label="Cancer death")
    ax.axvline(CHEMO_TRUE_HR, color="#B4436C", ls="--", lw=1, label=f"True effect built into the data ({CHEMO_TRUE_HR})")
    ax.axvline(1, color="#999", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels(e.method)
    ax.set_xlabel("Hazard ratio for chemotherapy (below 1 = lower risk)")
    ax.set_title("Regional breast cancer: confounding by age and how matching fixes it", loc="left", fontsize=11, fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3)
    charts["psm"] = save(fig, "chemo_effect_estimates")

    write_report(cases, cal, cox, est, bal, lr, len(matched) // 2, charts)
    print("Done:", OUT / "report.html")


def img(p):
    return f'<img src="data:image/png;base64,{base64.b64encode(Path(p).read_bytes()).decode()}" alt="{Path(p).stem}">'


def write_report(cases, cal, cox, est, bal, lr, n_pairs, charts):
    pct = lambda x: f"{x:.0%}"
    big = cal[cal.cases >= 200]
    worst = big.loc[big.difference.abs().idxmax()]
    ov = {lin: km_at(cases[cases.lineage == lin], "death_any_cause") for lin in ["Solid", "Lymphoid", "Myeloid"]}
    lung_d = cal[(cal.cancer == "Lung and bronchus") & (cal.stage == "Distant")].iloc[0]
    br_l = cal[(cal.cancer == "Breast (female)") & (cal.stage == "Localized")].iloc[0]
    myel = cal[(cal.cancer == "Multiple myeloma") & (cal.stage == "Distant")].iloc[0]
    hr_dist = cox.loc["stage_Distant", "hazard_ratio"]
    hr_reg = cox.loc["stage_Regional", "hazard_ratio"]
    hr_age = cox.loc["age_per_10y", "hazard_ratio"]
    e = est.set_index(["method", "outcome"]).hazard_ratio
    findings = [
        f"{len(cases):,} synthetic cases diagnosed 2015-2019 and followed to the end of 2024, classified from ICD-O-3 codes alone: {(cases.cancer_group == 'Solid tumor').sum():,} solid tumors and {(cases.cancer_group == 'Blood cancer').sum():,} blood cancers ({(cases.lineage == 'Lymphoid').sum():,} lymphoid, {(cases.lineage == 'Myeloid').sum():,} myeloid).",
        f"Synthetic 5-year cancer-specific survival matches SEER 5-year relative survival within {abs(worst.difference) * 100:.1f} percentage points for every cancer and stage group with 200 or more cases (largest gap: {worst.cancer}, {worst.stage}). Smaller groups, such as localized myeloma, vary more by chance.",
        f"Stage drives survival in solid tumors. Five-year overall survival is {pct(br_l.synthetic_overall_5yr)} for localized breast cancer and {pct(lung_d.synthetic_overall_5yr)} for distant lung cancer. In the Cox model, distant stage carries {hr_dist:.1f} times the hazard of death of localized stage (regional: {hr_reg:.1f} times), and each 10 years of age adds a factor of {hr_age:.2f}.",
        f"Blood cancers do not follow the solid tumor pattern. Myeloma is coded distant in most cases yet has {pct(myel.synthetic_overall_5yr)} 5-year overall survival, far above distant solid tumors, because summary stage means something different for a systemic disease. Five-year overall survival is {pct(ov['Solid'])} for solid tumors, {pct(ov['Lymphoid'])} for lymphoid and {pct(ov['Myeloid'])} for myeloid cancers in this mix (log-rank p for lymphoid vs. myeloid = {lr.p_value:.3g}).",
        f"Confounding demo: older women with regional breast cancer were less likely to get chemotherapy and more likely to die of other causes. The unadjusted all-cause hazard ratio for chemotherapy is {e[('Unadjusted (all patients)', 'All-cause death')]:.2f}, which overstates the benefit. After propensity matching on age and diagnosis year ({n_pairs:,} pairs), the all-cause hazard ratio moves to {e[('Propensity matched', 'All-cause death')]:.2f} and the cancer-death hazard ratio is {e[('Propensity matched', 'Cancer death')]:.2f}, close to the true {CHEMO_TRUE_HR} built into the data.",
    ]
    calt = cal.copy()
    for c in ["seer_relative_5yr", "synthetic_net_5yr", "synthetic_overall_5yr"]:
        calt[c] = calt[c].map(lambda x: f"{x:.1%}")
    calt["difference"] = calt.difference.map(lambda x: f"{x * 100:+.1f} pts")
    calt.columns = ["Cancer", "Stage", "Cases", "SEER 5-yr relative", "Synthetic 5-yr cancer-specific", "Synthetic 5-yr overall", "Difference"]
    coxt = cox.copy()
    coxt.index = [i.replace("stage_", "Stage: ").replace("cancer_", "Cancer: ").replace("age_per_10y", "Age (per 10 years)").replace("male", "Male sex") for i in coxt.index]
    coxt = coxt.map(lambda x: f"{x:.2f}" if x >= 0.01 else "<0.01")
    estt = est.copy()
    for c in ["hazard_ratio", "ci_low", "ci_high"]:
        estt[c] = estt[c].map(lambda x: f"{x:.2f}")
    balt = bal.copy()
    balt[["smd_before", "smd_after"]] = balt[["smd_before", "smd_after"]].map(lambda x: f"{x:.3f}")

    html = f"""<!DOCTYPE html><html><head><meta charset="utf-8"><title>Blood Cancer vs Solid Tumor Survival by Stage</title>
<style>body{{font-family:Segoe UI,Arial,sans-serif;max-width:980px;margin:32px auto;color:#222;line-height:1.5;padding:0 16px}}
.sub{{color:#666;margin-top:0}}img{{max-width:100%;border:1px solid #eee;margin:8px 0 24px}}
table{{border-collapse:collapse;width:100%;font-size:12px;margin-bottom:20px}}th,td{{border-bottom:1px solid #e5e5e5;padding:5px 8px;text-align:left}}
th{{background:#f6f8fa}}li{{margin-bottom:6px}}.note{{background:#f6f8fa;padding:12px 16px;font-size:13px}}</style></head><body>
<h1>Blood Cancer vs. Solid Tumor Survival by Stage</h1>
<p class="sub">Synthetic registry cases with NAACCR-style fields (ICD-O-3, SEER Summary Stage, Ann Arbor, AJCC TNM), calibrated to SEER Cancer Stat Facts 2016-2022.</p>
<h2>Key findings</h2><ul>{''.join(f'<li>{f}</li>' for f in findings)}</ul>
<h2>Calibration to SEER</h2>{img(charts['calibration'])}{calt.to_html(index=False, border=0)}
<h2>Solid tumors: survival by SEER Summary Stage</h2>{img(charts['solid_by_stage'])}
<h2>Blood cancers: lineage and Ann Arbor stage</h2>{img(charts['heme'])}
<h2>Cox model: all-cause mortality, solid tumors with known stage</h2>{coxt.to_html(border=0)}
<h2>Propensity score matching: chemotherapy in regional breast cancer</h2>{img(charts['psm'])}
{estt.to_html(index=False, border=0)}<p>Covariate balance (standardized mean difference, under 0.1 is balanced):</p>{balt.to_html(index=False, border=0)}
<h2>Method and limitations</h2><div class="note"><ul>
<li>Cases are synthetic, generated by src/generate_registry.py. Stage mix and survival are calibrated to SEER published figures; ages, sexes, and treatment patterns are assumptions.</li>
<li>Cancer type, blood vs. solid, and lymphoid vs. myeloid are derived in SQL from ICD-O-3 topography and histology codes (hematopoietic and lymphoid histologies 9590-9992), not from a stored label.</li>
<li>Cancer-specific survival treats other-cause deaths as censored, which approximates the net survival that SEER relative survival estimates. Overall survival counts all deaths.</li>
<li>AJCC TNM values are simplified and derived from summary stage for illustration. Leukemias have no standard stage; myeloma and lymphoma stage systems differ from solid tumor staging.</li>
<li>The chemotherapy effect is built into the data to show how confounding by age biases a naive comparison. It is a methods demonstration, not a clinical finding.</li>
</ul></div></body></html>"""
    (OUT / "report.html").write_text(html)


if __name__ == "__main__":
    main()
