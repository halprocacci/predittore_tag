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
    return df.sort_values("Totale (%)", ascending=False).reset_index(drop=True)

# ==============================================================================
# SIDEBAR
# ==============================================================================
with st.sidebar:
    st.header("Impostazioni")
    loss_type = st.selectbox("Loss", ["Chi2", "SSE"], index=0)
    n_starts = st.slider("Multi-start", 5, 50, 20, 5)
    min_display = st.number_input("Soglia output TAG (%)", 0.0, 5.0, 0.1, 0.1)
    sort_mode = st.radio(
        "Ordinamento tabelle",
        ["Ordine di eluizione (ECN)", "Abbondanza (%)"],
        index=0
    )
    with st.expander("Sigle FA riconosciute in automatico"):
        st.write(", ".join([f"**{k}** ({v})" for k, v in FA_DB.items()]))

# ==============================================================================
# INPUT
# ==============================================================================
DEFAULT_FAS = [
    ("P", 6.5),
    ("O", 40.6),
    ("S", 43.8),
    ("L", 3.3),
    ("ALTRO", 1.4),
]

if "num_fa_rows" not in st.session_state:
    st.session_state.num_fa_rows = len(DEFAULT_FAS)

def add_fa_row():
    st.session_state.num_fa_rows += 1

def remove_fa_row():
    if st.session_state.num_fa_rows > 2:
        st.session_state.num_fa_rows -= 1

col1, col2 = st.columns([1.15, 1])

fa_records = []
with col1:
    st.subheader("1. Acidi grassi")
    h1, h2, h3 = st.columns([1, 1, 1])
    h1.caption("Sigla FA")
    h2.caption("CN:DB")
    h3.caption("Valore (%)")

    for i in range(st.session_state.num_fa_rows):
        c_sigla, c_code, c_val = st.columns([1, 1, 1])
        def_sigla = DEFAULT_FAS[i][0] if i < len(DEFAULT_FAS) else ""
        def_val = DEFAULT_FAS[i][1] if i < len(DEFAULT_FAS) else 0.0

        with c_sigla:
            sigla_raw = st.text_input(
                f"Sigla FA {i+1}",
                value=def_sigla,
                key=f"fa_sigla_{i}",
                placeholder="es. P, O, Ln",
                label_visibility="collapsed"
            ).strip()

        # Normalizza maiuscole/minuscole se presente in FA_DB
        if sigla_raw in FA_DB:
            sigla = sigla_raw
            auto_code = FA_DB[sigla_raw]
        elif sigla_raw.lower() in FA_DB_LOWER:
            sigla, auto_code = FA_DB_LOWER[sigla_raw.lower()]
        else:
            sigla = sigla_raw
            auto_code = None

        with c_code:
            if auto_code is not None:
                st.info(f"**{auto_code}**")
                codice = auto_code
            elif sigla:
                codice = st.text_input(
                    f"CN:DB {i+1}",
                    key=f"fa_code_{i}",
                    placeholder="es. 16:0",
                    label_visibility="collapsed"
                ).strip()
            else:
                codice = ""

        with c_val:
            valore = st.number_input(
                f"Valore {i+1}",
                min_value=0.0,
                value=float(def_val),
                step=0.1,
                format="%.2f",
                key=f"fa_val_{i}",
                label_visibility="collapsed"
            )

        if sigla and valore > 0:
            fa_records.append({"Acido grasso": sigla, "CN:DB": codice, "Valore": valore})

    b_add, b_rem = st.columns([1, 1])
    b_add.button("➕ Aggiungi riga", on_click=add_fa_row, use_container_width=True)
    b_rem.button("➖ Rimuovi ultima", on_click=remove_fa_row, use_container_width=True)

fa_df = pd.DataFrame(fa_records).drop_duplicates(subset=["Acido grasso"], keep="last") if fa_records else pd.DataFrame()

if len(fa_df) < 2:
    st.stop()

fa_list = fa_df["Acido grasso"].tolist()
tot_fa = fa_df["Valore"].sum()
T = {row["Acido grasso"]: row["Valore"] / tot_fa for _, row in fa_df.iterrows()}

fa_info = {}
for _, row in fa_df.iterrows():
    fa = row["Acido grasso"]
    cn, db, resolved_code = parse_cndb(row["CN:DB"])
    fa_info[fa] = {"CN": cn, "DB": db, "Code": resolved_code}

with col2:
    st.subheader("2. TAG noti (da HPLC)")
    default_tags = pd.DataFrame({
        "sn-1/3": ["P", "S", "P"],
        "sn-2":   ["O", "O", "O"],
        "sn-3/1": ["P", "S", "S"],
        "%":      [2.4, 41.2, 10.5]
    })
    tag_df = st.data_editor(
        default_tags,
        num_rows="dynamic",
        use_container_width=True,
        column_config={
            "sn-1/3": st.column_config.SelectboxColumn(options=fa_list, required=True),
            "sn-2":   st.column_config.SelectboxColumn(options=fa_list, required=True),
            "sn-3/1": st.column_config.SelectboxColumn(options=fa_list, required=True),
            "%":      st.column_config.NumberColumn(min_value=0.0, max_value=100.0, format="%.2f", required=True),
        },
        key="tag_editor"
    )

tag_df = tag_df.dropna(subset=["sn-1/3", "sn-2", "sn-3/1", "%"])
known_tags = {}
for _, row in tag_df.iterrows():
    a, b, c = row["sn-1/3"], row["sn-2"], row["sn-3/1"]
    if a in T and b in T and c in T:
        a_c, c_c = sorted([a, c])
        known_tags[(a_c, b, c_c)] = float(row["%"])

if not known_tags:
    st.stop()

# ==============================================================================
# ACIDI GRASSI SENZA TAG NOTI
# ==============================================================================
fa_osservati = set(fa for tag in known_tags.keys() for fa in tag)
active_fas = [fa for fa in fa_list if fa in fa_osservati]
unobserved_fas = [fa for fa in fa_list if fa not in fa_osservati]

coupled_map = {}
frozen_fas = []

if unobserved_fas:
    st.subheader("Acidi grassi senza TAG noti")
    cols_unobs = st.columns(min(len(unobserved_fas), 4))
    opt_map = {"Fisso (distribuzione casuale)": None, **{f"Stessa probabilità di {fa}": fa for fa in active_fas}}
    opt_labels = list(opt_map.keys())

    for idx, fa in enumerate(unobserved_fas):
        with cols_unobs[idx % 4]:
            choice = st.selectbox(f"{fa} ({T[fa]*100:.1f}%)", opt_labels, key=f"rule_{fa}")
            parent = opt_map[choice]
            if parent is not None:
                coupled_map[fa] = parent
            else:
                frozen_fas.append(fa)

# ==============================================================================
# CALCOLO E OUTPUT
# ==============================================================================
st.divider()
if st.button("🚀 Calcola Predizione ed Eluizione", type="primary"):
    if len(active_fas) < 2:
        st.error("Servono almeno 2 acidi grassi distinti nei TAG noti.")
        st.stop()

    p2_opt, p13_opt, res, conv = solve_model(
        T, known_tags, active_fas, coupled_map, frozen_fas,
        loss_type=loss_type, n_starts=n_starts
    )

    if res is None:
        st.error("Nessuna convergenza.")
        st.stop()

    # Fit sui TAG noti
    fit_rows = []
    for tag, exp in known_tags.items():
        pred = predict_tag(tag, p2_opt, p13_opt)
        fit_rows.append({
            "TAG": "-".join(tag),
            "Reale (%)": round(exp, 2),
            "Predetto (%)": round(pred, 2),
            "Δ (%)": round(pred - exp, 2)
        })
    max_abs_err = max(abs(r["Δ (%)"]) for r in fit_rows)

    p_pop = known_tags.get(("P", "O", "P"))
    p_sos = known_tags.get(("S", "O", "S"))
    p_pos = known_tags.get(("P", "O", "S"))
    R_index = (p_pos / (2.0 * np.sqrt(p_pop * p_sos))) if (p_pop and p_sos and p_pos) else None

    cols_m = st.columns(4 if R_index is not None else 3)
    cols_m[0].metric(f"Loss ({loss_type})", f"{res.fun:.4f}")
    cols_m[1].metric("Scarto max fit", f"{max_abs_err:.2f}%")
    cols_m[2].metric("Convergenze", f"{conv}/{n_starts}")
    if R_index is not None:
        cols_m[3].metric("R (POS / 2√POP·SOS)", f"{R_index:.2f}")

   #is_blend_R = (R_index is not None) and (R_index < 0.65) and (min(p_pop, p_sos) >= 5.0)
    #if max_abs_err > 5.0 or is_blend_R:
     #   st.warning(f"Scarto elevato sul fit (max {max_abs_err:.2f}%): possibile blend fisico o deviazione dal modello 1,3-random-2-random.")

    # Profilo posizionale + Fit affiancati
    c_prof, c_fit = st.columns([1.4, 1])

    with c_prof:
        st.subheader("Profilo posizionale")
        prof_rows = []
        for fa in fa_list:
            alpha = (p2_opt[fa] / (3.0 * T[fa])) * 100.0
            stato = "Ottimizzato" if fa in active_fas else (f"Come {coupled_map[fa]}" if fa in coupled_map else "Fisso")
            prof_rows.append({
                "FA": fa,
                "CN:DB": fa_info[fa]["Code"] or "-",
                "Totale (%)": round(T[fa] * 100, 2),
                "In sn-2 (%)": round(alpha, 1),
                "In sn-1,3 (%)": round(100.0 - alpha, 1),
                "Stato": stato
            })
        st.dataframe(pd.DataFrame(prof_rows), use_container_width=True, hide_index=True)

    with c_fit:
        st.subheader("Fit sui TAG noti")
        st.dataframe(pd.DataFrame(fit_rows), use_container_width=True, hide_index=True)

    # Generazione TAG completi + raggruppamento per famiglia (nominata col regioisomero principale)
    df_all = generate_all_tags(T, p2_opt, p13_opt, fa_info)
    df_peaks = build_peaks_df(df_all)

    st.subheader(f"Picchi HPLC e Ordine di Eluizione (soglia ≥ {min_display}%)")
    df_peaks_show = sort_tags_df(df_peaks[df_peaks["Totale (%)"] >= min_display].copy(), sort_mode)
    df_peaks_show.index += 1

    st.dataframe(
        df_peaks_show.style.background_gradient(subset=["ECN"], cmap="viridis_r").format({
            "Totale (%)": "{:.2f}",
            "ECN": "{:.0f}",
            "CN Totale": "{:.0f}",
            "Doppi Legami": "{:.0f}",
            "Varianza": "{:.2f}"
        }, na_rep="-"),
        column_config={
            "Famiglia": st.column_config.TextColumn("Famiglia", width="small"),
            "Regioisomeri": st.column_config.TextColumn("Regioisomeri", width="large"),
            "Totale (%)": st.column_config.NumberColumn("Totale (%)", width="small"),
            "ECN": st.column_config.NumberColumn("ECN", width="small"),
            "CN Totale": st.column_config.NumberColumn("CN", width="small"),
            "Doppi Legami": st.column_config.NumberColumn("DB", width="small"),
            "Varianza": st.column_config.NumberColumn("Varianza", width="small"),
        },
        use_container_width=True
    )

    st.download_button(
        "Scarica Picchi HPLC (CSV)",
        sort_tags_df(df_peaks, sort_mode).to_csv(index=False).encode("utf-8"),
        "tag_picchi_hplc.csv",
        "text/csv"
    )
