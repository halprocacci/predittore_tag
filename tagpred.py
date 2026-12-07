import streamlit as st
import pandas as pd
import numpy as np
from scipy.optimize import minimize

st.set_page_config(page_title="TAG Analyzer - HPLC & Predizione", layout="wide")
st.title("TAG Analyzer: Predizione & Ordine di Eluizione")

# Dizionario interno CN:DB
FA_DB = {
    'Bu': '4:0', 'Co': '6:0', 'Cy': '8:0', 'C': '10:0', 'La': '12:0',
    'M': '14:0', 'P': '16:0', 'Po': '16:1', 'S': '18:0', 'O': '18:1',
    'L': '18:2', 'Ln': '18:3', 'A': '20:0', 'G': '20:1', 'B': '22:0',
    'E': '22:1', 'Lg': '24:0'
}
FA_DB_LOWER = {k.lower(): (k, v) for k, v in FA_DB.items()}

# ==============================================================================
# MOTORE MATEMATICO (1,3-random-2-random) & ELUIZIONE (ECN)
# ==============================================================================
def parse_cndb(code):
    code = str(code).strip() if code else ""
    if ":" in code:
        try:
            cn, db = map(int, code.split(":"))
            return cn, db, code
        except ValueError:
            return None, None, code
    return None, None, ""

def compute_elution_metrics(combo, fa_info):
    infos = [fa_info.get(fa) for fa in combo]
    if any(info is None or info["CN"] is None for info in infos):
        return np.nan, np.nan, np.nan, np.nan
    cns = [info["CN"] for info in infos]
    dbs = [info["DB"] for info in infos]
    cn_tot = sum(cns)
    db_tot = sum(dbs)
    ecn = cn_tot - (2 * db_tot)
    var_cn = float(np.var(cns))
    return ecn, cn_tot, db_tot, var_cn

def build_pools(x, T, active_fas, coupled_map, frozen_fas):
    p2 = {fa: T[fa] for fa in frozen_fas}
    for fa, val in zip(active_fas, x):
        p2[fa] = val
    for child, parent in coupled_map.items():
        p2[child] = p2[parent] * (T[child] / T[parent])
    p13 = {fa: (3.0 * T[fa] - p2[fa]) / 2.0 for fa in T.keys()}
    return p2, p13

def predict_tag(tag, p2, p13):
    a, b, c = tag
    sym = 1.0 if a == c else 2.0
    return sym * p13[a] * p2[b] * p13[c] * 100.0

def solve_model(T, known_tags, active_fas, coupled_map, frozen_fas, loss_type="Chi2", n_starts=20):
    target_sum = 1.0 - sum(T[fa] for fa in frozen_fas)

    bounds = []
    for fa in active_fas:
        low = max(0.0, 3.0 * T[fa] - 2.0)
        high = min(1.0, 3.0 * T[fa])
        for child, parent in coupled_map.items():
            if parent == fa:
                low = max(low, (T[fa] / T[child]) * (3.0 * T[child] - 2.0))
                high = min(high, T[fa] / T[child])
        bounds.append((low, high))

    def sum_constraint(x):
        p2, _ = build_pools(x, T, active_fas, coupled_map, frozen_fas)
        non_frozen = active_fas + list(coupled_map.keys())
        return sum(p2[fa] for fa in non_frozen) - target_sum

    def loss_fn(x):
        p2, p13 = build_pools(x, T, active_fas, coupled_map, frozen_fas)
        if loss_type == "Chi2":
            return sum(((predict_tag(tag, p2, p13) - exp) ** 2) / max(exp, 1e-6)
                       for tag, exp in known_tags.items())
        return sum((predict_tag(tag, p2, p13) - exp) ** 2 for tag, exp in known_tags.items())

    rng = np.random.default_rng(42)
    starts = [np.array([T[fa] for fa in active_fas])]
    for _ in range(n_starts - 1):
        starts.append(np.array([rng.uniform(lo, hi) for lo, hi in bounds]))

    best_res = None
    converged = 0
    for x0 in starts:
        res = minimize(
            loss_fn, x0, method="SLSQP", bounds=bounds,
            constraints={"type": "eq", "fun": sum_constraint},
            options={"ftol": 1e-10, "maxiter": 500}
        )
        if res.success:
            converged += 1
            if best_res is None or res.fun < best_res.fun:
                best_res = res

    if best_res is None:
        return None, None, None, 0

    p2_opt, p13_opt = build_pools(best_res.x, T, active_fas, coupled_map, frozen_fas)
    return p2_opt, p13_opt, best_res, converged

def generate_all_tags(T, p2, p13, fa_info):
    fas = list(T.keys())
    rows = []
    for b in fas:
        for i, a in enumerate(fas):
            for j in range(i, len(fas)):
                c = fas[j]
                pred = predict_tag((a, b, c), p2, p13)
                ecn, cn_tot, db_tot, var_cn = compute_elution_metrics((a, b, c), fa_info)
                comp_key = "".join(sorted([a, b, c]))
                rows.append({
                    "TAG (Regioisomero)": f"{a}-{b}-{c}",
                    "_comp_key": comp_key,
                    "Predetto (%)": pred,
                    "ECN": ecn,
                    "CN Totale": cn_tot,
                    "Doppi Legami": db_tot,
                    "Varianza": var_cn
                })
    return pd.DataFrame(rows)

def build_peaks_df(df_all):
    peak_rows = []
    for _, grp in df_all.groupby("_comp_key"):
        grp_sorted = grp.sort_values("Predetto (%)", ascending=False)
        dominant_tag = grp_sorted.iloc[0]["TAG (Regioisomero)"]
        total_pct = grp_sorted["Predetto (%)"].sum()
        regio_str = "  •  ".join(
            f"{row['TAG (Regioisomero)']}: {row['Predetto (%)']:.2f}%"
            for _, row in grp_sorted.iterrows()
            if row["Predetto (%)"] >= 0.01
        )
        peak_rows.append({
            "Famiglia": dominant_tag,
            "Regioisomeri": regio_str,
            "Totale (%)": total_pct,
            "ECN": grp_sorted.iloc[0]["ECN"],
            "CN Totale": grp_sorted.iloc[0]["CN Totale"],
            "Doppi Legami": grp_sorted.iloc[0]["Doppi Legami"],
            "Varianza": grp_sorted.iloc[0]["Varianza"],
        })
    return pd.DataFrame(peak_rows)

def sort_tags_df(df, sort_mode):
    if sort_mode == "Ordine di eluizione (ECN)":
        return df.sort_values(
            by=["ECN", "Doppi Legami", "Varianza", "Totale (%)"],
            ascending=[True, False, False, False],
            na_position="last"
        ).reset_index(drop=True)
    return df.
