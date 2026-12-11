"""Generate a synthetic, registry-style cancer case file calibrated to SEER published survival.

Each case follows NAACCR-style fields: ICD-O-3 topography and histology, behavior, SEER Summary Stage
(or Ann Arbor stage for DLBCL), a simplified AJCC TNM, treatment flags, vital status, and survival months.

Survival is built from two parts so the data can be checked against SEER:
  - cancer-specific hazard set so 5-year net survival matches SEER 5-year relative survival by stage
  - background (other-cause) mortality that rises with age (Gompertz model)

Run from the project root:
    python src/generate_registry.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(1729)
FOLLOW_UP_END = pd.Timestamp("2024-12-31")
DX_YEARS = range(2015, 2020)

# cancer: (cases, mean age, share female)
COHORTS = {
    "Breast (female)": (6000, 62, 1.0),
    "Lung and bronchus": (4000, 71, 0.5),
    "Prostate": (4000, 67, 0.0),
    "Colorectal": (3000, 66, 0.48),
    "CLL": (1500, 70, 0.42),
    "Multiple myeloma": (1200, 69, 0.45),
    "DLBCL": (1500, 66, 0.45),
    "CML": (500, 64, 0.43),
}
CHEMO_TRUE_HR = 0.75          # true cancer-specific effect of chemotherapy in regional breast cancer
GOMPERTZ_B = 0.085            # other-cause mortality rises about 8.5% per year of age
GOMPERTZ_A = np.log(0.018) - GOMPERTZ_B * 70   # about 1.8% yearly other-cause mortality at age 70


def cancer_hazard(s5):
    return -np.log(min(s5, 0.995)) / 5.0


def background_time(age):
    h0 = np.exp(GOMPERTZ_A + GOMPERTZ_B * age)
    u = RNG.random(len(age))
    return np.log(1 - GOMPERTZ_B * np.log(u) / h0) / GOMPERTZ_B


def tnm(stage, n):
    if stage == "Localized":
        return RNG.choice(["T1", "T2"], n, p=[0.6, 0.4]), np.repeat("N0", n), np.repeat("M0", n), RNG.choice(["I", "II"], n, p=[0.7, 0.3])
    if stage == "Regional":
        t = RNG.choice(["T1", "T2", "T3", "T4"], n, p=[0.25, 0.4, 0.25, 0.1])
        nn = RNG.choice(["N1", "N2", "N3"], n, p=[0.65, 0.25, 0.10])
        return t, nn, np.repeat("M0", n), np.where(nn == "N1", "II", "III")
    if stage == "Distant":
        return RNG.choice(["T1", "T2", "T3", "T4"], n), RNG.choice(["N0", "N1", "N2", "N3"], n), np.repeat("M1", n), np.repeat("IV", n)
    return np.repeat("TX", n), np.repeat("NX", n), np.repeat("MX", n), np.repeat("Unknown", n)


def main():
    bench = pd.read_csv(ROOT / "data/reference/seer_benchmarks.csv")
    codes = pd.read_csv(ROOT / "data/reference/icdo3_codes.csv").set_index("cancer")
    frames = []
    for cancer, (n, mean_age, female) in COHORTS.items():
        b = bench[bench.cancer == cancer]
        stages = b.stage.values
        probs = b.seer_pct_of_cases.values / b.seer_pct_of_cases.sum()
        df = pd.DataFrame({
            "cancer": cancer,
            "age_at_dx": np.clip(RNG.normal(mean_age, 11, n), 20, 95).round().astype(int),
            "sex": np.where(RNG.random(n) < female, "Female", "Male"),
            "year_of_dx": RNG.choice(list(DX_YEARS), n),
            "stage": RNG.choice(stages, n, p=probs),
        })
        df["dx_date"] = pd.to_datetime(df.year_of_dx.astype(str) + "-01-01") + pd.to_timedelta(RNG.integers(0, 365, n), unit="D")
        s5 = df.stage.map(dict(zip(b.stage, b.seer_5yr_relative_survival_pct / 100)))
        lam = s5.map(cancer_hazard).values

        df["chemotherapy"] = "Unknown"
        if cancer == "Breast (female)":
            reg = (df.stage == "Regional").values
            p_chemo = 1 / (1 + np.exp(-(1.5 - 0.09 * (df.age_at_dx - 60))))
            chemo = reg & (RNG.random(n) < p_chemo)
            df.loc[reg, "chemotherapy"] = np.where(chemo[reg], "Yes", "No")
            # Solve for the regional baseline hazard so the regional mix still averages to SEER survival.
            target, share = s5[reg].iloc[0], chemo[reg].mean()
            base = brentq(lambda l: share * np.exp(-l * CHEMO_TRUE_HR * 5) + (1 - share) * np.exp(-l * 5) - target, 1e-6, 5)
            lam[reg] = np.where(chemo[reg], base * CHEMO_TRUE_HR, base)

        t_cancer = RNG.exponential(1 / lam)
        t_other = background_time(df.age_at_dx.values.astype(float))
        t_censor_admin = (FOLLOW_UP_END - df.dx_date).dt.days.values / 365.25
        t_lost = RNG.exponential(1 / 0.02, n)             # about 2% a year lost to follow-up
        t = np.minimum.reduce([t_cancer, t_other, t_censor_admin, t_lost])
        df["survival_months"] = np.floor(t * 12).astype(int)
        df["vital_status"] = np.where((t == t_cancer) | (t == t_other), "Dead", "Alive")
        df["cause_of_death"] = np.select([t == t_cancer, t == t_other], ["Cancer", "Other cause"], "Alive or censored")

        c = codes.loc[cancer]
        df["primary_site_icdo3"] = c.topography_code
        df["histology_icdo3"] = c.histology_code
        df["behavior_icdo3"] = c.behavior

        df["seer_summary_stage"] = df.stage
        df["ann_arbor_stage"] = ""
        df["ajcc_t"] = df["ajcc_n"] = df["ajcc_m"] = df["ajcc_stage_group"] = ""
        if cancer == "DLBCL":
            df["ann_arbor_stage"] = df.stage
            df["seer_summary_stage"] = ""
        elif cancer in ("CLL", "CML"):
            df["seer_summary_stage"] = "Not applicable (no standard staging)"
        elif c.group == "Solid tumor":
            for s in df.stage.unique():
                m = (df.stage == s).values
                t_, n_, m_, g_ = tnm(s, m.sum())
                df.loc[m, "ajcc_t"], df.loc[m, "ajcc_n"], df.loc[m, "ajcc_m"], df.loc[m, "ajcc_stage_group"] = t_, n_, m_, g_
        frames.append(df.drop(columns=["stage", "cancer"]))

    out = pd.concat(frames, ignore_index=True).sample(frac=1, random_state=7).reset_index(drop=True)
    out.insert(0, "patient_id", [f"R{i:06d}" for i in range(1, len(out) + 1)])
    out["dx_date"] = out.dx_date.dt.date
    (ROOT / "data/synthetic").mkdir(parents=True, exist_ok=True)
    out.to_csv(ROOT / "data/synthetic/registry_cases.csv", index=False)
    print(f"{len(out)} cases written")


if __name__ == "__main__":
    main()
