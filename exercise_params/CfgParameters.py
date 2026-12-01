import os
import sys
import re
import json
import warnings
import sqlite3
from datetime import datetime
from pathlib import Path
from difflib import SequenceMatcher

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from scipy.optimize import curve_fit
from sklearn.ensemble import RandomForestRegressor, GradientBoostingRegressor
from sklearn.model_selection import cross_val_score

warnings.filterwarnings("ignore")

K_RISE_BOUNDS     = (0.010, 0.050)   
TAU1_BOUNDS       = (15.0,  60.0)   
TAU2_BOUNDS       = (100.0, 500.0)  
A1_FRAC_BOUNDS    = (0.25,  0.75)    
TAU_RATIO_MIN     = 2.0              
R2_MIN_RISE       = 0.50             
R2_MIN_RECOVERY   = 0.60            
RISE_WINDOW_S     = 90.0            


#  HELPERS DE INPUT  (idênticos ao V4)

def ask_str(prompt, valid=None):
    while True:
        val = input(prompt).strip()
        if not val:
            print("  ⚠ Campo obrigatório.")
            continue
        if valid and val not in valid:
            print(f"  ⚠ Opções válidas: {valid}")
            continue
        return val

def ask_int(prompt):
    while True:
        try:
            return int(input(prompt).strip())
        except ValueError:
            print("  ⚠ Insere um número inteiro.")

def ask_float(prompt):
    while True:
        try:
            return float(input(prompt).strip())
        except ValueError:
            print("  ⚠ Insere um número (ex: 72.5).")

def ask_float_optional(prompt):
    while True:
        val = input(prompt).strip()
        if val == "":
            return None
        try:
            return float(val)
        except ValueError:
            print("  ⚠ Insere um número ou Enter para saltar.")

def ask_db_path(prompt):
    """Pede o caminho da base de dados SQLite e valida-o antes de continuar."""
    while True:
        raw = input(prompt).strip().strip('"').strip("'").replace("\\ ", " ")
        if not raw:
            print("  ⚠ Campo obrigatório.")
            continue
        path = os.path.abspath(os.path.expanduser(raw))
        if not os.path.isfile(path):
            # sqlite3.connect() criaria uma BD vazia em vez de falhar
            print(f"  ⚠ Ficheiro não encontrado: {path}")
            continue
        try:
            c = sqlite3.connect(Path(path).as_uri() + "?mode=ro", uri=True)
            try:
                tables = {r[0].upper() for r in c.execute(
                    "SELECT name FROM sqlite_master WHERE type='table'")}
            finally:
                c.close()
        except sqlite3.DatabaseError as e:
            print(f"  ⚠ Não é uma base de dados SQLite válida: {e}")
            continue
        missing = {"SUBJECT", "DATA_TYPE", "SESSION"} - tables
        if missing:
            print(f"  ⚠ Tabelas em falta na BD: {', '.join(sorted(missing))}")
            continue
        return path

def ask_yes_no(prompt, default=True):
    hint = "[S/n]" if default else "[s/N]"
    while True:
        val = input(f"{prompt} {hint}: ").strip().lower()
        if val == "":
            return default
        if val in ("s", "sim", "y", "yes"):
            return True
        if val in ("n", "nao", "não", "no"):
            return False
        print("  ⚠ Responde com s ou n.")




_LOOP_RE = re.compile(r'^loop\s+\d+\s+round\s+\d+\s*[-–]\s*(.+)$', re.IGNORECASE)
_MIST_RE = re.compile(r'^mist\d+_(.+)$', re.IGNORECASE)

def normalize_activity(name: str) -> str:
    n = name.strip()
    m = _LOOP_RE.match(n)
    if m:
        return m.group(1).strip()
    m = _MIST_RE.match(n)
    if m:
        return m.group(1).strip()
    return n


def hr_from_met(met: float, age: int, weight: float, sex: str, **_) -> float:
    hr_max  = 208 - 0.7 * age
    hr_rest = 64 if sex.lower() == "male" else 67
    vo2max  = (60 - 0.55 * age) if sex.lower() == "male" else (48 - 0.37 * age)
    vo2max  = max(vo2max, 20.0)
    pct_vo2r = np.clip((met * 3.5 - 3.5) / max(vo2max - 3.5, 1.0), 0.0, 1.0)
    return float(np.clip(hr_rest + pct_vo2r * (hr_max - hr_rest), 40, hr_max))

def vo2_from_met(met: float, **_) -> float:
    return float(met * 3.5)

def vco2_from_met(met: float, **_) -> float:
    rq = 0.70 + 0.30 * min(met / 12.0, 1.0)
    return float(met * 3.5 * rq)

def rr_from_met(met: float, **_) -> float:
    return float(np.clip(10.0 + 3.0 * met, 8.0, 65.0))



SENSORS_CONFIG = {
    "heart_rate":       {"pattern": "%heart%", "exclude": None,      "physio_fn": None,           "label": "Heart Rate",   "unit": "bpm",          "color": "#2563EB"},
    "MET":              {"pattern": "%met%",   "exclude": None,      "physio_fn": None,           "label": "MET",          "unit": "kcal/kg.h",    "color": "#059669"},
    "VO2":              {"pattern": "%vo2%",   "exclude": "%vco2%",  "physio_fn": vo2_from_met,   "label": "VO2",          "unit": "ml/kg/min",    "color": "#DC2626"},
    "VCO2":             {"pattern": "%vco2%",  "exclude": None,      "physio_fn": vco2_from_met,  "label": "VCO2",         "unit": "ml/kg/min",    "color": "#D97706"},
    "respiration_rate": {"pattern": "%respir%","exclude": None,      "physio_fn": rr_from_met,    "label": "Resp. Rate",   "unit": "breaths/min",  "color": "#7C3AED"},
    "temperature":      {"pattern": "%temp%",  "exclude": None,      "physio_fn": None,           "label": "Temperature",  "unit": "°C",           "color": "#DB2777"},
    "oximeter":         {"pattern": "%oxim%",  "exclude": None,      "physio_fn": None,           "label": "SpO2",         "unit": "%",            "color": "#0891B2"},
}



def get_conn(db_path: str):
    conn = sqlite3.connect(db_path)
    conn.row_factory = sqlite3.Row
    return conn

def search_patients(conn, age, age_tol, weight, weight_tol, height, height_tol, sex):
    params, conds = {}, []
    if age is not None:
        conds.append("age BETWEEN :a1 AND :a2")
        params["a1"], params["a2"] = age - age_tol, age + age_tol
    if weight is not None:
        conds.append("weight BETWEEN :w1 AND :w2")
        params["w1"], params["w2"] = weight - weight_tol, weight + weight_tol
    if height is not None:
        conds.append("height BETWEEN :h1 AND :h2")
        params["h1"], params["h2"] = height - height_tol, height + height_tol
    if sex is not None:
        conds.append("LOWER(sex) = LOWER(:sex)")
        params["sex"] = sex
    where = ("WHERE " + " AND ".join(conds)) if conds else ""
    return pd.read_sql(f"""
        SELECT patient_id, age, height, weight, sex,
               fat_percentage, muscle_percentage
        FROM SUBJECT {where} ORDER BY patient_id
    """, conn, params=params)

def load_sensor_data(conn, patient_ids: list, pattern: str, exclude: str = None) -> pd.DataFrame:
    if not patient_ids:
        return pd.DataFrame()
    phs    = ",".join("?" * len(patient_ids))
    params = list(patient_ids) + [pattern.lower()]
    excl_clause = ""
    if exclude:
        excl_clause = "AND LOWER(dt.name) NOT LIKE ?"
        params.append(exclude.lower())
    return pd.read_sql(f"""
        SELECT s.patient_id, s.activity, s.value, s.timestamp,
               dt.name AS sensor_name, dt.unit AS sensor_unit
        FROM SESSION s
        JOIN DATA_TYPE dt ON dt.sensor_id = s.sensor_id
        WHERE s.patient_id IN ({phs})
          AND LOWER(dt.name) LIKE ?
          {excl_clause}
        ORDER BY s.patient_id, s.activity, s.timestamp
    """, conn, params=params)

def load_met_ranking(conn) -> dict:
    met = {}
    try:
        dt = pd.read_sql("SELECT sensor_id FROM DATA_TYPE WHERE LOWER(name) = 'met'", conn)
        if dt.empty:
            dt = pd.read_sql("SELECT sensor_id, name FROM DATA_TYPE WHERE LOWER(name) LIKE '%met%'", conn)
        if not dt.empty:
            met_sensor_id = int(dt["sensor_id"].iloc[0])
            df = pd.read_sql("""
                SELECT activity, AVG(value) as met_mean
                FROM SESSION WHERE sensor_id = :sid
                GROUP BY activity ORDER BY met_mean
            """, conn, params={"sid": met_sensor_id})
            if not df.empty:
                for _, row in df.iterrows():
                    met[str(row["activity"]).strip()] = float(row["met_mean"])
                print(f"  → MET lido do banco — {len(met)} atividades")
                return met
    except Exception as e:
        print(f"  ⚠ Erro ao ler MET: {e}")
    print("  ⚠ Sensor MET não encontrado no banco.")
    return {}


MET_STANDARD_DEFAULTS = {
    "rest": 1.0, "sitting": 1.3, "baseline": 1.3, "lying": 1.0,
    "standing": 1.5, "pause": 1.2, "recovery": 1.5, "slow walk": 2.5,
    "walking": 3.5, "light": 3.0, "low": 3.0, "moderate": 5.0,
    "medium": 5.0, "high": 8.0, "intense": 9.0, "vigorous": 10.0,
    "running": 9.8, "sprint": 15.0,
    "squats": 5.0, "crunches": 4.5, "sit-ups": 4.5, "jumping jacks": 7.7,
    "at": 6.0, "cfi": 4.0, "feedback": 1.5,
    "pre": 1.5, "post": 1.5, "ecg": 1.2, "p3": 1.5,
}

def assign_standard_met(activity_name: str, rank_position: float) -> float:
    name = normalize_activity(activity_name).lower()
    for key, val in MET_STANDARD_DEFAULTS.items():
        if key in name:
            return val
    return 1.0 + rank_position * 9.0

def build_standard_met_table(met_db_table: dict) -> dict:
    if not met_db_table:
        return {}
    sorted_acts = sorted(met_db_table.items(), key=lambda x: x[1])
    n = len(sorted_acts)
    std_table = {}
    for i, (act, _) in enumerate(sorted_acts):
        rank = i / max(n - 1, 1)
        std_table[act] = assign_standard_met(act, rank)
    return std_table



PAT_FEATS = ["age", "weight", "height", "sex_enc", "fat", "muscle", "bmi"]

def signal_stats(vals):
    v = np.array(vals, dtype=float)
    if not len(v):
        return dict(mean=np.nan, std=np.nan, vmin=np.nan, vmax=np.nan, median=np.nan)
    return dict(mean=np.mean(v), std=np.std(v),
                vmin=np.min(v), vmax=np.max(v), median=np.median(v))

def build_features(patients_df: pd.DataFrame, sensor_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for (pid, act), grp in sensor_df.groupby(["patient_id", "activity"]):
        pat = patients_df[patients_df["patient_id"] == pid]
        if pat.empty:
            continue
        pat   = pat.iloc[0]
        stats = signal_stats(grp["value"].values)
        rows.append({
            "patient_id":  pid,
            "activity":    act,
            "sensor_unit": grp["sensor_unit"].iloc[0],
            "age":     pat["age"],
            "weight":  pat["weight"],
            "height":  pat["height"],
            "sex_enc": 1 if str(pat["sex"]).lower().strip() == "male" else 0,
            "fat":     pat["fat_percentage"]    if pd.notna(pat.get("fat_percentage"))    else -1,
            "muscle":  pat["muscle_percentage"] if pd.notna(pat.get("muscle_percentage")) else -1,
            "bmi":     pat["weight"] / ((pat["height"] / 100) ** 2),
            **{f"sig_{k}": v for k, v in stats.items()},
        })
    return pd.DataFrame(rows)

def predict_signal_ml(feat_df: pd.DataFrame, target: dict, activity: str) -> dict | None:
    sub = feat_df[feat_df["activity"] == activity].copy()
    if len(sub) < 3:
        return None
    X = sub[PAT_FEATS].fillna(-1)
    y = sub["sig_mean"].fillna(sub["sig_mean"].median())
    mask = y.notna() & X.notna().all(axis=1)
    X, y = X[mask], y[mask]
    if len(X) < 3:
        return None
    rf = RandomForestRegressor(n_estimators=150, random_state=42, n_jobs=-1)
    gb = GradientBoostingRegressor(n_estimators=150, random_state=42)
    rf.fit(X, y)
    gb.fit(X, y)
    x_new = pd.DataFrame([{
        "age":     target["age"],
        "weight":  target["weight"],
        "height":  target["height"],
        "sex_enc": 1 if target["sex"].lower() == "male" else 0,
        "fat":     target.get("fat")    or -1,
        "muscle":  target.get("muscle") or -1,
        "bmi":     target["weight"] / ((target["height"] / 100) ** 2),
    }])
    ensemble   = (rf.predict(x_new)[0] + gb.predict(x_new)[0]) / 2
    tree_preds = np.array([t.predict(x_new)[0] for t in rf.estimators_])
    r2 = None
    if len(X) >= 5:
        r2 = float(cross_val_score(rf, X, y, cv=min(5, len(X)), scoring="r2").mean())
    unit = sub["sensor_unit"].iloc[0] if "sensor_unit" in sub.columns else ""
    return dict(pred=float(ensemble), ci_lo=float(np.percentile(tree_preds, 5)),
                ci_hi=float(np.percentile(tree_preds, 95)), n=len(X), r2=r2,
                real_vals=y.values, unit=unit)

def name_similarity(a: str, b: str) -> float:
    return SequenceMatcher(None, a.lower(), b.lower()).ratio()

def _interpolate_ml(activity: str, known_activities: list,
                    ml_results: dict, unit: str) -> dict | None:
    valid_acts = [a for a in known_activities if ml_results.get(a)]
    if not valid_acts:
        return None
    norm_q = normalize_activity(activity).lower()
    sims   = {a: max(name_similarity(norm_q, normalize_activity(a).lower()), 0.01) for a in valid_acts}
    total  = sum(sims.values())
    w      = {a: s / total for a, s in sims.items()}
    return dict(pred=sum(w[a] * ml_results[a]["pred"] for a in valid_acts),
                ci_lo=sum(w[a] * ml_results[a]["ci_lo"] for a in valid_acts),
                ci_hi=sum(w[a] * ml_results[a]["ci_hi"] for a in valid_acts),
                unit=unit, real_vals=np.array([]))

def resolve_sensor_for_activity(sensor_key, activity, known_activities,
                                 ml_results, std_met_table, met_db_table, target):
    cfg = SENSORS_CONFIG[sensor_key]
    if activity in std_met_table:
        met_std = std_met_table[activity]
    else:
        if std_met_table:
            norm_q = normalize_activity(activity).lower()
            sims   = {a: max(name_similarity(norm_q, normalize_activity(a).lower()), 0.01) for a in std_met_table}
            total  = sum(sims.values())
            w      = {a: s / total for a, s in sims.items()}
            met_std = sum(w[a] * std_met_table[a] for a in std_met_table)
        else:
            met_std = 3.0

    physio_fn = cfg["physio_fn"]
    if sensor_key == "heart_rate":
        physio_anchor = hr_from_met(met_std, target["age"], target["weight"], target["sex"])
    elif sensor_key == "MET":
        physio_anchor = met_std
    elif physio_fn is not None:
        physio_anchor = physio_fn(met=met_std)
    else:
        physio_anchor = None

    ml_res = ml_results.get(activity)
    if ml_res is None:
        ml_res = _interpolate_ml(activity, known_activities, ml_results, cfg["unit"])

    if physio_anchor is not None:
        anchor = physio_anchor
    elif ml_res:
        anchor = ml_res["pred"]
    else:
        anchor = 0.0

    if ml_res:
        spread = abs(ml_res["ci_hi"] - ml_res["ci_lo"]) / 2
        unit   = ml_res.get("unit", cfg["unit"])
    else:
        spread = abs(anchor) * 0.10
        unit   = cfg["unit"]

    return dict(anchor=anchor, physio=physio_anchor, met_std=met_std,
                ci_lo=max(0.0, anchor - spread), ci_hi=anchor + spread,
                spread=spread, unit=unit,
                ml_pred=ml_res["pred"] if ml_res else None,
                real_vals=ml_res["real_vals"] if ml_res else np.array([]))


def to_seconds(val):
    try:    return float(val)
    except Exception:
        try:    return pd.to_datetime(val).timestamp()
        except: return 0.0

def get_real_signals(sensor_df: pd.DataFrame, activity: str) -> list:
    sub  = sensor_df[sensor_df["activity"] == activity]
    sigs = []
    for _, grp in sub.groupby("patient_id"):
        ts   = grp["timestamp"].apply(to_seconds).values
        vals = grp["value"].values
        if len(vals) > 5:
            sigs.append(vals[np.argsort(ts)])
    return sigs

def synthesize_segment(real_signals: list, pred_mean: float,
                        pred_std: float, n_points: int) -> np.ndarray:
    pred_std = max(pred_std, abs(pred_mean) * 0.02)
    if not real_signals:
        noise = np.random.normal(0, pred_std * 0.15, n_points)
        return np.clip(pred_mean + noise, 0, None)
    interp = [np.interp(np.linspace(0, 1, n_points), np.linspace(0, 1, len(s)), s)
              for s in real_signals if len(s) > 1]
    if not interp:
        return np.full(n_points, pred_mean)
    shape      = np.mean(interp, axis=0)
    shape_norm = (shape - shape.mean()) / (shape.std() + 1e-8)
    noise      = np.random.normal(0, pred_std * 0.10, n_points)
    signal     = pred_mean + shape_norm * pred_std * 0.4 + noise
    return np.clip(signal, 0, None)

def physiological_transition(v_from: float, v_to: float,
                              n_points: int, delta_met: float) -> np.ndarray:
    t = np.linspace(0, 1, n_points)
    if abs(delta_met) < 0.5:
        s = 3 * t**2 - 2 * t**3
        return v_from + (v_to - v_from) * s
    elif delta_met < 0:
        tau   = max(0.15, 0.8 / abs(delta_met))
        decay = 1 - np.exp(-t / tau)
        return v_from + (v_to - v_from) * decay
    else:
        tau       = max(0.15, 0.7 / delta_met)
        rise      = 1 - np.exp(-t / tau)
        overshoot = 0.04 * (v_to - v_from) * np.exp(-((t - 0.3)**2) / (2 * 0.05**2))
        return v_from + (v_to - v_from) * rise + overshoot

def find_closest_patient(patients_df: pd.DataFrame, target: dict) -> tuple:
    df = patients_df.copy()
    for col in ["age", "weight", "height"]:
        rng = df[col].max() - df[col].min()
        df[f"{col}_n"] = (df[col] - df[col].min()) / rng if rng > 0 else 0.0
    t_age_n    = (target["age"]    - df["age"].min())    / max(df["age"].max()    - df["age"].min(),    1)
    t_weight_n = (target["weight"] - df["weight"].min()) / max(df["weight"].max() - df["weight"].min(), 1)
    t_height_n = (target["height"] - df["height"].min()) / max(df["height"].max() - df["height"].min(), 1)
    df["dist"] = np.sqrt((df["age_n"] - t_age_n)**2 + (df["weight_n"] - t_weight_n)**2 +
                         (df["height_n"] - t_height_n)**2)
    closest = df.loc[df["dist"].idxmin()]
    return int(closest["patient_id"]), float(closest["dist"])

TRANSITION_SECS = 15
SPS = 8

def build_full_timeline(sequence, resolved_all, sensor_data, known_activities, closest_patient_id):
    full_t, full_activity = [], []
    full_signals = {sk: [] for sk in resolved_all}
    full_real    = {sk: [] for sk in resolved_all}
    prev_vals, prev_met, prev_act = {sk: None for sk in resolved_all}, None, None
    t_cursor = 0.0

    for seg_i, (activity, dur_s) in enumerate(sequence):
        n_pts   = max(10, int(dur_s * SPS))
        met_now = resolved_all.get("MET", {}).get(activity, {}).get("anchor", 3.0)

        if prev_met is not None:
            n_tr    = max(4, int(TRANSITION_SECS * SPS))
            delta_m = met_now - prev_met
            t_tr    = np.linspace(-TRANSITION_SECS, 0, n_tr) + t_cursor
            full_t        += list(t_tr)
            full_activity += [f"{prev_act}→{activity}"] * n_tr
            for sk in resolved_all:
                if prev_vals[sk] is None:
                    full_signals[sk] += [np.nan] * n_tr
                else:
                    anchor_now = resolved_all[sk][activity]["anchor"]
                    trans = physiological_transition(prev_vals[sk], anchor_now, n_tr, delta_m)
                    full_signals[sk] += list(trans)
                full_real[sk] += [np.nan] * n_tr

        t_seg = np.linspace(0, dur_s, n_pts) + t_cursor
        full_t        += list(t_seg)
        full_activity += [activity] * n_pts

        for sk in resolved_all:
            res    = resolved_all[sk].get(activity, {})
            anchor = res.get("anchor", 0.0)
            spread = res.get("spread", anchor * 0.10)
            df_sensor = sensor_data.get(sk, pd.DataFrame())
            real_sigs = get_real_signals(df_sensor, activity)
            if not real_sigs and activity not in known_activities:
                for ka in known_activities:
                    real_sigs = get_real_signals(df_sensor, ka)
                    if real_sigs:
                        break
            seg = synthesize_segment(real_sigs, anchor, spread, n_pts)
            full_signals[sk] += list(seg)
            prev_vals[sk]     = float(seg[-1])
            if closest_patient_id is not None and not df_sensor.empty:
                sub = df_sensor[(df_sensor["patient_id"] == closest_patient_id) &
                                (df_sensor["activity"]   == activity)]
                if not sub.empty:
                    sub   = sub.sort_values("timestamp")
                    vals  = sub["value"].values.astype(float)
                    interp = np.interp(np.linspace(0, 1, n_pts), np.linspace(0, 1, len(vals)), vals)
                    full_real[sk] += list(interp)
                else:
                    full_real[sk] += [np.nan] * n_pts
            else:
                full_real[sk] += [np.nan] * n_pts

        prev_met = met_now
        prev_act = activity
        t_cursor += dur_s

    data = {"Time": full_t, "Activity": full_activity}
    for sk in resolved_all:
        cfg = SENSORS_CONFIG.get(sk, {})
        lbl = cfg.get("label", sk)
        min_len  = len(full_t)
        pred_col = (full_signals[sk] + [np.nan] * min_len)[:min_len]
        real_col = (full_real[sk]    + [np.nan] * min_len)[:min_len]
        data[f"{lbl}"]         = pred_col
        data[f"{lbl}_Patient"] = real_col
    return pd.DataFrame(data)

def save_csv(df: pd.DataFrame, target: dict, directory: str) -> str:
    df["Age"] = target["age"]; df["Height"] = target["height"]
    df["Weight"] = target["weight"]; df["Sex"] = target["sex"]
    max_num = -1
    for root, dirs, files in os.walk(directory):
        for file in files:
            if file.startswith("HR_TEST") and file.endswith(".csv"):
                try:
                    max_num = max(max_num, int(file.replace("HR_TEST","").replace(".csv","")))
                except ValueError:
                    pass
    name = os.path.join(directory, f"HR_TEST{max_num + 1}.csv")
    df.to_csv(name, index=False)
    print(f"  [✓] CSV guardado: {name}")
    return name

def ask_sequence(known_activities: list, std_met_table: dict) -> list:
    print("\n" + "─"*60)
    print("  CONSTRUIR SEQUÊNCIA DE ATIVIDADES")
    print("─"*60)
    print("  Atividades no banco (MET padrão atribuído):")
    for i, act in enumerate(known_activities, 1):
        met_str = f"MET={std_met_table[act]:.1f}" if act in std_met_table else "MET=?"
        norm    = normalize_activity(act)
        tag     = f"  [={norm}]" if norm != act else ""
        print(f"    {i:2d}. {act:40s}  {met_str}{tag}")
    print("\n  Pode escrever o número, o nome exato, ou qualquer nome livre.")
    print("  Para terminar pressione Enter sem texto.\n" + "─"*60)
    sequence = []
    while True:
        raw = input(f"\n  Atividade {len(sequence)+1}: ").strip()
        if not raw:
            if not sequence:
                print("  ⚠ Adiciona pelo menos uma atividade.")
                continue
            break
        if raw.isdigit():
            idx = int(raw) - 1
            if 0 <= idx < len(known_activities):
                activity = known_activities[idx]
            else:
                print(f"  ⚠ Número inválido (1–{len(known_activities)}).")
                continue
        else:
            exact   = [a for a in known_activities if a.lower() == raw.lower()]
            partial = [a for a in known_activities if raw.lower() in a.lower()]
            if exact:
                activity = exact[0]
            elif len(partial) == 1:
                activity = partial[0]
                print(f"    → Reconhecido como '{activity}'")
            elif len(partial) > 1:
                print(f"  ⚠ Ambíguo: {partial}. Sê mais específico.")
                continue
            else:
                activity = raw
        is_free = activity not in known_activities
        if is_free:
            norm = normalize_activity(activity)
            print(f"    → '{activity}' não está no banco — interpolação: '{norm}'")
        while True:
            dur = input(f"  Duração de '{activity}' (s): ").strip()
            try:
                d = float(dur)
                if d > 0:
                    break
                print("    ⚠ Duração deve ser > 0.")
            except ValueError:
                print("    ⚠ Insere um número.")
        sequence.append((activity, d))
        print(f"    ✓ [{len(sequence)}] {activity}  {d}s")
    return sequence



def _normalize_ts(ts_array) -> np.ndarray:
    """Converte array de timestamps para segundos relativos começando em 0."""
    t = np.array([to_seconds(v) for v in ts_array], dtype=float)
    return t - t[0]

def _smooth_signal(values: np.ndarray, window: int = 11) -> np.ndarray:
    """Suavização com média móvel ponderada (numpy puro, sem scipy)."""
    n = len(values)
    if n < window + 2:
        return values.copy()
    w   = max(3, window)

    kern = np.bartlett(w)
    kern /= kern.sum()
    pad  = w // 2
    padded = np.pad(values.astype(float), pad, mode='edge')
    return np.convolve(padded, kern, mode='valid')[:n]

def _fit_exp_loglinear(t: np.ndarray, y: np.ndarray) -> tuple | None:

    mask = y > 0
    if mask.sum() < 5:
        return None
    t_m, y_m = t[mask], y[mask]
    log_y = np.log(y_m)
    # [1, t] * [log_A, -k]^T = log_y
    A_mat = np.column_stack([np.ones_like(t_m), t_m])
    try:
        coeffs, *_ = np.linalg.lstsq(A_mat, log_y, rcond=None)
        log_A, neg_k = coeffs
        A = np.exp(log_A)
        k = -neg_k
        if k <= 0 or not np.isfinite(A) or not np.isfinite(k):
            return None
        return float(A), float(k)
    except Exception:
        return None


def _r2(y_true: np.ndarray, y_pred: np.ndarray) -> float:
    ss_res = np.sum((y_true - y_pred) ** 2)
    ss_tot = np.sum((y_true - y_true.mean()) ** 2)
    return float(1 - ss_res / ss_tot) if ss_tot > 0 else 0.0


def _hr_rise_model(t, HR_0, HR_plateau, k):
    """Modelo first-order: HR(t) = HR_0 + (HR_∞ - HR_0)·(1 - exp(-k·t))."""
    return HR_0 + (HR_plateau - HR_0) * (1.0 - np.exp(-k * t))


def _fit_hr_rise(t: np.ndarray, hr: np.ndarray,
                  window_s: float = RISE_WINDOW_S) -> dict | None:
    if len(t) < 15:
        return None

    t = np.asarray(t, dtype=float)
    t = t - t[0]               # normaliza para começar em 0
    hr = np.asarray(hr, dtype=float)

    # Janela aguda (step-like)
    mask = t <= window_s
    if mask.sum() < 10:
        mask = t <= min(150.0, t[-1])
    t_fit  = t[mask]
    hr_fit = hr[mask]

    HR_0_obs   = float(np.median(hr_fit[:3]))
    HR_end_obs = float(np.median(hr_fit[-3:]))

    if HR_end_obs - HR_0_obs < 10.0:
        return None  # subida não-significativa

    k_min, k_max = K_RISE_BOUNDS
    try:
        popt, _ = curve_fit(
            _hr_rise_model,
            t_fit, hr_fit,
            p0=[HR_0_obs, HR_end_obs * 1.05, 0.02],
            bounds=(
                [HR_0_obs - 5.0, HR_0_obs + 5.0, k_min],
                [HR_0_obs + 5.0, HR_0_obs + 200.0, k_max],
            ),
            maxfev=5000,
        )
    except Exception:
        return None

    HR_0_fit, HR_plateau_fit, k_fit = popt
    hr_pred = _hr_rise_model(t_fit, *popt)
    r2 = _r2(hr_fit, hr_pred)

    if not np.isfinite(r2) or r2 < R2_MIN_RISE:
        return None
    if not (k_min <= k_fit <= k_max):
        return None

    return dict(
        k_per_s=float(k_fit),
        tau_s=float(1.0 / k_fit),
        hr_plateau_bpm=float(HR_plateau_fit),
        hr_0_bpm=float(HR_0_fit),
        method="scipy_bounded",
        window_s=float(window_s),
        n_points=int(mask.sum()),
        r2=float(r2),
    )


def _hr_recovery_model(t, A1, tau1, A2, tau2, HR_rest):

    return HR_rest + A1 * np.exp(-t / tau1) + A2 * np.exp(-t / tau2)


def _fit_hr_recovery_from_peak(conn, patient_id: int, hr_rest: float) -> dict | None:

    df_all = pd.read_sql("""
        SELECT s.value, s.timestamp
        FROM SESSION s JOIN DATA_TYPE dt ON dt.sensor_id = s.sensor_id
        WHERE s.patient_id = :pid AND LOWER(dt.name) LIKE '%heart%'
        ORDER BY s.timestamp
    """, conn, params={"pid": patient_id})

    if df_all.empty:
        return None

    df_all = df_all.drop_duplicates("timestamp").sort_values("timestamp")
    hr_all = _smooth_signal(df_all["value"].values.astype(float), window=21)
    t_all  = df_all["timestamp"].values.astype(float)
    t_all  = t_all - t_all[0]

    # Pico de HR
    peak_idx = int(np.argmax(hr_all))
    hr_peak  = hr_all[peak_idx]

    if hr_peak < hr_rest + 30:
        return None   

    t_rec  = t_all[peak_idx:] - t_all[peak_idx]
    hr_rec = hr_all[peak_idx:]

    if t_rec[-1] < 120 or len(t_rec) < 30:
        return None   

    offset = float(hr_rec[0] - hr_rest)
    if offset < 20.0:
        return None

    t1_lo, t1_hi = TAU1_BOUNDS
    t2_lo, t2_hi = TAU2_BOUNDS

    def _model(t, A1, tau1, A2, tau2):
        return _hr_recovery_model(t, A1, tau1, A2, tau2, hr_rest)

    p0 = [0.4 * offset, 30.0, 0.6 * offset, 200.0]
    bounds = (
        [0.0, t1_lo, 0.0, t2_lo],
        [offset * 1.5, t1_hi, offset * 1.5, t2_hi],
    )

    try:
        popt, _ = curve_fit(_model, t_rec, hr_rec,
                             p0=p0, bounds=bounds, maxfev=10000)
    except Exception:
        return None

    A1, tau1, A2, tau2 = popt

    if tau1 > tau2:
        A1, tau1, A2, tau2 = A2, tau2, A1, tau1

    amp_total = A1 + A2
    if amp_total <= 0:
        return None

    a1_frac = A1 / amp_total
    a1_lo, a1_hi = A1_FRAC_BOUNDS
    if not (a1_lo <= a1_frac <= a1_hi):
        return None
    if tau2 / tau1 < TAU_RATIO_MIN:
        return None

    hr_pred = _model(t_rec, A1, tau1, A2, tau2)
    r2 = _r2(hr_rec, hr_pred)
    if not np.isfinite(r2) or r2 < R2_MIN_RECOVERY:
        return None

    return dict(
        A1=float(A1), tau1_s=float(tau1),
        A2=float(A2), tau2_s=float(tau2),
        a1_fraction=float(a1_frac),
        tau_ratio=float(tau2 / tau1),
        r2=float(r2),
    )


def _get_hr_series(conn, patient_id: int, activity: str) -> pd.DataFrame:
    return pd.read_sql("""
        SELECT s.value, s.timestamp
        FROM SESSION s
        JOIN DATA_TYPE dt ON dt.sensor_id = s.sensor_id
        WHERE s.patient_id = :pid
          AND LOWER(dt.name) LIKE '%heart%'
          AND s.activity = :act
        ORDER BY s.timestamp
    """, conn, params={"pid": patient_id, "act": activity})


def _get_vo2_series(conn, patient_id: int, activity: str) -> pd.DataFrame:
    return pd.read_sql("""
        SELECT s.value, s.timestamp
        FROM SESSION s
        JOIN DATA_TYPE dt ON dt.sensor_id = s.sensor_id
        WHERE s.patient_id = :pid
          AND LOWER(dt.name) LIKE '%vo2%'
          AND LOWER(dt.name) NOT LIKE '%vco2%'
          AND s.activity = :act
        ORDER BY s.timestamp
    """, conn, params={"pid": patient_id, "act": activity})


def _get_rr_series(conn, patient_id: int, activity: str) -> pd.DataFrame:
    return pd.read_sql("""
        SELECT s.value, s.timestamp
        FROM SESSION s
        JOIN DATA_TYPE dt ON dt.sensor_id = s.sensor_id
        WHERE s.patient_id = :pid
          AND LOWER(dt.name) LIKE '%respir%'
          AND s.activity = :act
        ORDER BY s.timestamp
    """, conn, params={"pid": patient_id, "act": activity})


#  FUNÇÃO PRINCIPAL: extract_patient_params()

def extract_patient_params(conn, patients_df: pd.DataFrame, target: dict) -> dict:


    pids   = patients_df["patient_id"].tolist()
    is_male = target["sex"].lower() == "male"
    age    = target["age"]

    print("\n" + "━"*60)
    print(" Parameters Calculation")
    print("━"*60)

    # HR REST
    print("\n  [1/6] HR de repouso...")
    hr_rest_vals_base = []   # de Baseline
    hr_rest_vals_p5   = []   # percentil 5 global

    for pid in pids:

        df_all = pd.read_sql("""
            SELECT s.value FROM SESSION s
            JOIN DATA_TYPE dt ON dt.sensor_id = s.sensor_id
            WHERE s.patient_id = :pid AND LOWER(dt.name) LIKE '%heart%'
        """, conn, params={"pid": pid})
        if not df_all.empty:
            p5 = float(df_all["value"].quantile(0.05))
            if 30 < p5 < 100:           # sanidade fisiológica
                hr_rest_vals_p5.append(p5)

        # Baseline (quando disponível)
        df_b = _get_hr_series(conn, pid, "Baseline")
        if not df_b.empty:
            tail = df_b.tail(max(10, int(len(df_b) * 0.2)))
            val  = float(tail["value"].median())
            if 30 < val < 100:          # rejeitar se claramente não está em repouso
                hr_rest_vals_base.append(val)

    if hr_rest_vals_base:
        hr_rest = float(np.median(hr_rest_vals_base))
        source  = f"Baseline ({len(hr_rest_vals_base)} pacientes)"
    elif hr_rest_vals_p5:
        hr_rest = float(np.median(hr_rest_vals_p5))
        source  = f"percentil 5 global ({len(hr_rest_vals_p5)} pacientes)"
    else:
        hr_rest = 64.0 if is_male else 67.0
        source  = "fórmula (sem dados de repouso válidos)"

    print(f"    → HR_rest = {hr_rest:.1f} bpm  [{source}]")

    #  HR MAX e k_rise 
    print("\n  [2/6] HR máximo e taxa de subida k_rise (high exercise)...")
    hr_max_vals  = []
    k_rise_vals  = []
    n_fit_rise   = 0

    for pid in pids:
        df_ex = _get_hr_series(conn, pid, "high exercise")
        if df_ex.empty or len(df_ex) < 30:
            continue

        df_ex = df_ex.drop_duplicates("timestamp").sort_values("timestamp")
        hr_vals = df_ex["value"].values.astype(float)

        # HR max: percentil 95 (robusto a outliers)
        hr_max_vals.append(float(np.percentile(hr_vals, 95)))

        # V6: o _fit_hr_rise restringe-se internamente à janela aguda (primeiros
        # ~90 s do segmento) para mitigar o viés introduzido pela rampa do CPET.
        hr_smooth = _smooth_signal(hr_vals, window=15)
        t_full    = _normalize_ts(df_ex["timestamp"].values)

        result = _fit_hr_rise(t_full, hr_smooth)
        if result:
            k_rise_vals.append(result["k_per_s"])
            n_fit_rise += 1

    hr_max = float(np.median(hr_max_vals)) if hr_max_vals else float(220 - 0.7 * age)
    # Fallback fisiológico: k ≈ 0.02 /s ↔ τ ≈ 50 s  (Linnarsson 1974; Rossiter 2011)
    k_rise = float(np.median(k_rise_vals)) if k_rise_vals else 0.020

    print(f"    → {len(hr_max_vals)} pacientes com high exercise")
    print(f"    → HR_max  = {hr_max:.1f} bpm  (fórmula 220-0.7*age = {220 - 0.7*age:.1f})")
    print(f"    → k_rise  = {k_rise:.5f} /s  (τ = {1.0/k_rise:.1f} s)  "
          f"[{n_fit_rise} fits válidos de {len(pids)} pacientes]")
    if k_rise_vals:
        print(f"               intervalo: [{min(k_rise_vals):.5f}, {max(k_rise_vals):.5f}]  "
              f"σ={np.std(k_rise_vals):.5f}")
    else:
        print("    ⚠  Nenhum fit válido — usando default fisiológico (Linnarsson 1974)")

    #  Recuperação de HR (tau1, tau2) 
    print("\n  [3/6] Parâmetros de recuperação (tau1, tau2) — a partir do pico de HR...")
    tau1_vals, tau2_vals, a1_frac_vals = [], [], []
    n_fit_rec = 0

    for pid in pids:
        result = _fit_hr_recovery_from_peak(conn, pid, hr_rest)
        if result:
            tau1_vals.append(result["tau1_s"])
            tau2_vals.append(result["tau2_s"])
            a1_frac_vals.append(result["a1_fraction"])
            n_fit_rec += 1

    tau1     = float(np.median(tau1_vals))     if tau1_vals     else 27.0
    tau2     = float(np.median(tau2_vals))     if tau2_vals     else 170.0
    a1_frac  = float(np.median(a1_frac_vals))  if a1_frac_vals  else 0.50

    print(f"    → {n_fit_rec} fits de recuperação válidos de {len(pids)} pacientes")
    print(f"    → tau1 = {tau1:.1f} s  (componente rápida — retirada vagal)")
    print(f"    → tau2 = {tau2:.1f} s  (componente lenta  — retirada simpática)")
    print(f"    → τ₂/τ₁ = {tau2/tau1:.2f}  (separação de escalas; ≥ 2 para bi-exp não-degenerada)")
    print(f"    → A1_frac = {a1_frac:.3f}  (fracção da componente rápida)")
    if not tau1_vals:
        print("    ⚠  Nenhum fit válido — usando defaults fisiológicos (Imai 1994; Pierpont 2004)")

    print("\n  [4/6] VO2max (high exercise)...")
    vo2max_vals = []

    for _, pat_row in patients_df.iterrows():
        pid    = int(pat_row["patient_id"])
        weight = float(pat_row["weight"])
        if weight <= 0:
            continue

        df_vo2 = _get_vo2_series(conn, pid, "high exercise")
        if df_vo2.empty:
            continue

        vo2_ml_per_kg = df_vo2["value"].quantile(0.95) / weight
        if 10.0 < vo2_ml_per_kg < 90.0:   # sanity check fisiológico
            vo2max_vals.append(vo2_ml_per_kg)

    if vo2max_vals:
        vo2max = float(np.median(vo2max_vals))
        print(f"    → {len(vo2max_vals)} pacientes com VO2 válido")
        print(f"    → VO2max = {vo2max:.1f} ml/kg/min  "
              f"(fórmula ≈ {(60-0.55*age) if is_male else (48-0.37*age):.1f})")
    else:
        vo2max = (60 - 0.55 * age) if is_male else (48 - 0.37 * age)
        vo2max = max(vo2max, 20.0)
        print(f"    ⚠  Sem dados de VO2 — usando fórmula: {vo2max:.1f} ml/kg/min")

    print("\n  [5/6] Quociente Respiratório (RQ = VCO2/VO2)...")
    rq_rest_vals, rq_ex_vals = [], []

    for _, pat_row in patients_df.iterrows():
        pid    = int(pat_row["patient_id"])
        weight = float(pat_row["weight"])
        if weight <= 0:
            continue

        for act, rq_list in [("Baseline", rq_rest_vals), ("high exercise", rq_ex_vals)]:
            df_vo2  = _get_vo2_series(conn, pid, act)
            df_vco2 = pd.read_sql("""
                SELECT s.value FROM SESSION s
                JOIN DATA_TYPE dt ON dt.sensor_id = s.sensor_id
                WHERE s.patient_id = :pid AND LOWER(dt.name) LIKE '%vco2%'
                  AND s.activity = :act
            """, conn, params={"pid": pid, "act": act})

            if not df_vo2.empty and not df_vco2.empty:
                vo2_med  = df_vo2["value"].median()
                vco2_med = df_vco2["value"].median()
                if vo2_med > 0:
                    rq = vco2_med / vo2_med
                    if 0.6 < rq < 1.2:
                        rq_list.append(rq)

    rq_rest = float(np.median(rq_rest_vals)) if rq_rest_vals else 0.85
    rq_ex   = float(np.median(rq_ex_vals))   if rq_ex_vals   else 0.95
    print(f"    → RQ repouso   = {rq_rest:.3f}  ({len(rq_rest_vals)} pacientes)")
    print(f"    → RQ exercício = {rq_ex:.3f}  ({len(rq_ex_vals)} pacientes)")

    print("\n  [6/6] Taxa respiratória (RR)...")
    rr_rest_vals, rr_ex_vals = [], []

    for pid in pids:
        for act, rr_list in [("Baseline", rr_rest_vals), ("high exercise", rr_ex_vals)]:
            df_rr = _get_rr_series(conn, pid, act)
            if not df_rr.empty:
                med = float(df_rr["value"].median())
                if 4 < med < 80:
                    rr_list.append(med)

    rr_rest = float(np.median(rr_rest_vals)) if rr_rest_vals else rr_from_met(1.3)
    rr_ex   = float(np.median(rr_ex_vals))   if rr_ex_vals   else rr_from_met(8.0)
    print(f"    → RR repouso   = {rr_rest:.1f} breaths/min  ({len(rr_rest_vals)} pacientes)")
    print(f"    → RR exercício = {rr_ex:.1f} breaths/min  ({len(rr_ex_vals)} pacientes)")

    params = {
        # ── Heart Rate kinetics (vão directamente para Nervous.cpp) ──
        "hr_rest_bpm":          round(hr_rest, 2),
        "hr_max_bpm":           round(hr_max, 2),
        "k_rise_per_s":         round(k_rise, 6),
        "tau1_recovery_s":      round(tau1, 2),
        "tau2_recovery_s":      round(tau2, 2),
        "a1_fraction":          round(a1_frac, 4),
        "a2_fraction":          round(1.0 - a1_frac, 4),

        # ── VO2 / Energy (→ Energy.cpp) ──
        "vo2max_ml_per_kg_min": round(vo2max, 2),
        "rq_rest":              round(rq_rest, 4),
        "rq_exercise":          round(rq_ex, 4),

        # ── Respiratory Rate (→ Respiratory.cpp) ──
        "rr_rest_breaths_min":     round(rr_rest, 2),
        "rr_exercise_breaths_min": round(rr_ex, 2),

        # ── Dados do paciente-alvo (contexto) ──
        "target_age_yr":        target["age"],
        "target_sex":           target["sex"],
        "target_weight_kg":     target["weight"],
        "target_height_cm":     target["height"],
        "target_fat_pct":       target.get("fat"),
        "target_muscle_pct":    target.get("muscle"),

        # ── Metadados do fit ──
        "cohort_size":          len(pids),
        "n_fitted_hr_rise":     n_fit_rise,
        "n_fitted_hr_recovery": n_fit_rec,
        "n_vo2max_patients":    len(vo2max_vals),
        "n_hr_max_patients":    len(hr_max_vals),     # V6.1: 0 → hr_max veio da fórmula
        "hr_rest_source":       source,               # V6.1: proveniência do HR_rest
    }

    print("\n" + "━"*60)
    print("  RESUMO DOS PARÂMETROS EXTRAÍDOS PARA BIOGEARS")
    print("━"*60)
    print(f"  {'Parâmetro':<32s}  {'Valor':>12s}  {'Unidade'}")
    print("  " + "─"*58)
    rows_display = [
        ("HR rest",           params["hr_rest_bpm"],          "bpm"),
        ("HR max",            params["hr_max_bpm"],           "bpm"),
        ("k rise",            params["k_rise_per_s"],         "1/s  (Nervous.cpp: k)"),
        ("tau1 recovery",     params["tau1_recovery_s"],      "s   (Nervous.cpp: tau1)"),
        ("tau2 recovery",     params["tau2_recovery_s"],      "s   (Nervous.cpp: tau2)"),
        ("A1 fraction",       params["a1_fraction"],          "—   (A1/(A1+A2))"),
        ("VO2max",            params["vo2max_ml_per_kg_min"], "ml/kg/min"),
        ("RQ rest",           params["rq_rest"],              "—"),
        ("RQ exercise",       params["rq_exercise"],          "—"),
        ("RR rest",           params["rr_rest_breaths_min"],  "breaths/min"),
        ("RR exercise",       params["rr_exercise_breaths_min"], "breaths/min"),
    ]
    for name, val, unit in rows_display:
        print(f"  {name:<32s}  {val:>12.4f}  {unit}")
    print("━"*60)

    return params


#  EXPORTAÇÃO PARA BIOGEARS

def export_biogears_params(params: dict, output_path: str) -> str:

    fname = (f"biogears_params"
             f"_{params['target_sex'].lower()}"
             f"_{params['target_age_yr']}yr"
             f"_{params['target_weight_kg']:.0f}kg.json")

    full_path = os.path.join(output_path, fname)

    with open(full_path, "w", encoding="utf-8") as f:
        json.dump(params, f, indent=2, ensure_ascii=False)

    print(f"\n  [✓] Parâmetros BioGears guardados em: {full_path}")
    return full_path

CFG_SOURCE = "coorte"

_BIOGEARS_DEFAULT_LINES = [
    "#   k_rise     = 0.025000   (tau=40s, step exercise)",
    "#   hr_max_bpm = 220-age    (fórmula genérica)",
    "#   tau1       = 76.050000",
    "#   tau2       = 76.060000  (igual a tau1 — mono-exponencial disfarçado)",
    "#   a1_frac    = 0.637000",
    "#   a2_frac    = 0.363000",
]


def _at_bound(value: float, bound: float, tol: float = 1e-6) -> bool:
    return abs(value - bound) <= tol


def cfg_warnings(params: dict) -> list:

    w = []
    k = params["k_rise_per_s"]
    if params["n_fitted_hr_rise"] == 0:
        w.append("k_rise: nenhum fit válido -> default 0.020 /s (Linnarsson 1974)")
    elif _at_bound(k, K_RISE_BOUNDS[0]):
        w.append(f"k_rise: mediana no limite INFERIOR do fit ({K_RISE_BOUNDS[0]:.3f} /s) "
                 f"-> valor imposto pelo bound, não medido")
    elif _at_bound(k, K_RISE_BOUNDS[1]):
        w.append(f"k_rise: mediana no limite SUPERIOR do fit ({K_RISE_BOUNDS[1]:.3f} /s) "
                 f"-> valor imposto pelo bound, não medido")

    if params.get("n_hr_max_patients", 1) == 0:
        w.append("hr_max_bpm: sem dados de 'high exercise' -> fórmula de fallback")

    if params["n_fitted_hr_recovery"] == 0:
        w.append("tau1/tau2/a1_frac: nenhum fit válido -> defaults de literatura "
                 "(27 s / 170 s / 0.50; Imai 1994, Pierpont 2004)")
    else:
        for name, key, (lo, hi) in (("tau1", "tau1_recovery_s", TAU1_BOUNDS),
                                    ("tau2", "tau2_recovery_s", TAU2_BOUNDS)):
            v = params[key]
            if _at_bound(v, lo):
                w.append(f"{name}: mediana no limite INFERIOR do fit ({lo:g} s) "
                         f"-> valor imposto pelo bound, não medido")
            elif _at_bound(v, hi):
                w.append(f"{name}: mediana no limite SUPERIOR do fit ({hi:g} s) "
                         f"-> valor imposto pelo bound, não medido")
    return w


def _id_lines(ids: list, per_line: int = 12) -> list:
    ids = [str(i) for i in ids]
    out = []
    for j in range(0, len(ids), per_line):
        label = "#   patient_ids        : " if j == 0 else "#                        "
        out.append(label + ",".join(ids[j:j + per_line]))
    return out or ["#   patient_ids        : (nenhum)"]


def write_biogears_cfg(params: dict, out_dir: str, provenance: dict,
                       runtime_dir: str | None = None) -> str:

    k      = params["k_rise_per_s"]
    hr_max = params["hr_max_bpm"]
    tau1   = params["tau1_recovery_s"]
    tau2   = params["tau2_recovery_s"]
    a1     = params["a1_fraction"]
    a2     = params["a2_fraction"]

    # O Nervous.cpp não valida o que lê: garantir aqui valores fisicamente válidos.
    vals = (k, hr_max, tau1, tau2, a1, a2)
    if (not all(np.isfinite(v) for v in vals)
            or k <= 0 or hr_max <= 0 or tau1 <= 0 or tau2 <= 0
            or not (0.0 <= a1 <= 1.0) or abs(a1 + a2 - 1.0) > 1e-3):
        raise ValueError(f"Parâmetros inválidos para o .cfg: k={k}, hr_max={hr_max}, "
                         f"tau1={tau1}, tau2={tau2}, a1={a1}, a2={a2}")

    sex    = params["target_sex"]
    age    = params["target_age_yr"]
    weight = params["target_weight_kg"]
    height = params["target_height_cm"]
    n_coh  = params["cohort_size"]

    os.makedirs(out_dir, exist_ok=True)
    base = f"exercise_params_active_{sex}_{age}yr_{weight:g}kg"
    path = os.path.join(out_dir, base + ".cfg")
    n = 2
    while os.path.exists(path):
        path = os.path.join(out_dir, f"{base}_{n}.cfg")
        n += 1

    pv  = provenance
    tol = pv["tolerances"]
    src = "mediana da coorte" if pv["cfg_source"] == "coorte" else "só o paciente mais próximo"
    lines = [
        "# exercise_params_active.cfg",
        f"# Auto-gerado por prediction_V6.py  {datetime.now():%Y-%m-%d %H:%M}",
        f"# Paciente : {sex}, {age} yr, {weight:.1f} kg, {height:.1f} cm  |  Coorte : {n_coh} pacientes",
        "#",
        "# Copiar para o directório de runtime do BioGears (ao lado do executável)",
        "# com o nome exercise_params_active.cfg.",
        "# Nervous.cpp carrega este ficheiro automaticamente quando params_calculated=true.",
        "#",
        "# Proveniência (permite reproduzir este ficheiro):",
        f"#   base de dados      : {os.path.basename(pv['db_path'])}",
        f"#   tolerâncias        : idade ±{tol[0]:g} yr, peso ±{tol[1]:g} kg, altura ±{tol[2]:g} cm",
        "#   fallback da busca  : "
        + ("SIM — critérios ×2 e SEM filtro de sexo" if pv["search_fallback"] else "não"),
        "#   rótulos de sexo    : " + ", ".join(f"{s}={c}" for s, c in pv["sex_counts"].items()),
        f"#   paciente próximo   : ID={pv['closest_pid']}  (distância normalizada {pv['closest_dist']:.3f})",
        f"#   origem dos valores : {src}",
        f"#   fits válidos       : subida {params['n_fitted_hr_rise']}/{n_coh}, "
        f"recuperação {params['n_fitted_hr_recovery']}/{n_coh}",
        f"#   HR_rest dos fits   : {params['hr_rest_bpm']:.1f} bpm  [{params.get('hr_rest_source', '?')}]",
    ]
    lines += _id_lines(pv["patient_ids"])

    warns = cfg_warnings(params)
    if warns:
        lines += ["#", "# AVISOS:"] + [f"#   - {w}" for w in warns]

    lines += ["#", "# Valores originais BioGears (para comparação):"]
    lines += _BIOGEARS_DEFAULT_LINES
    lines += [
        "#",
        f"k_rise={k:.6f}",
        f"hr_max_bpm={hr_max:.2f}",
        f"tau1={tau1:.4f}",
        f"tau2={tau2:.4f}",
        f"a1_frac={a1:.6f}",
        f"a2_frac={a2:.6f}",
    ]
    text = "\n".join(lines) + "\n"

    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    print(f"\n  [✓] .cfg BioGears gerado: {path}")
    for w in warns:
        print(f"      ⚠ {w}")

    if runtime_dir:
        os.makedirs(runtime_dir, exist_ok=True)
        active = os.path.join(runtime_dir, "exercise_params_active.cfg")
        with open(active, "w", encoding="utf-8", newline="\n") as f:
            f.write(text)
        print(f"  [✓] Activo no runtime do BioGears: {active}")

    return path


#  MAIN  

def main():
    print("\n" + "═"*60)
    print("   PATIENT ML PREDICTOR V5 — MULTI-SENSOR + BIOGEARS PARAMS")
    print("═"*60)

    db_path  = ask_db_path("\n🗄  Database SQLite path (.db): ")
    out_dir  = os.path.dirname(os.path.abspath(__file__))

    cfg_dir  = out_dir                
    biogears_runtime_dir = None      

    # Dados do paciente-alvo
    print("\n👤  PARÂMETROS DO PACIENTE-ALVO")
    age    = ask_int  ("   Idade (anos)      : ")
    sex    = ask_str  ("   Sexo (Male/Female): ", valid=["Male", "Female"])
    weight = ask_float("   Peso  (kg)        : ")
    height = ask_float("   Altura (cm)       : ")
    fat    = ask_float_optional("   % Gordura  (Enter para saltar): ")
    muscle = ask_float_optional("   % Músculo  (Enter para saltar): ")

    print("\n🔍  TOLERÂNCIAS DE BUSCA")
    if ask_yes_no("   Personalizar tolerâncias?", default=False):
        age_tol    = ask_int  ("   Tolerância de idade  ±anos : ")
        weight_tol = ask_float("   Tolerância de peso   ±kg   : ")
        height_tol = ask_float("   Tolerância de altura ±cm   : ")
    else:
        age_tol, weight_tol, height_tol = 10, 15.0, 15.0

    target = dict(age=age, sex=sex, weight=weight, height=height,
                  fat=fat, muscle=muscle)

    print("\n" + "─"*60 + "\n  A processar...\n")

    conn = get_conn(db_path)

    # [0] MET
    print("[0/5] Carregando MET do banco...")
    met_db_table  = load_met_ranking(conn)
    std_met_table = build_standard_met_table(met_db_table)

    # [1] Pacientes similares
    print("\n[1/5] Buscando pacientes similares...")
    tolerances_used = (age_tol, weight_tol, height_tol)
    search_fallback = False
    patients_df = search_patients(conn, age, age_tol, weight, weight_tol, height, height_tol, sex)
    if patients_df.empty:
        print("  ⚠ Sem resultados — alargando critérios (×2) e REMOVENDO o filtro de sexo...")
        tolerances_used = (age_tol*2, weight_tol*2, height_tol*2)
        search_fallback = True
        patients_df = search_patients(conn, age, age_tol*2, weight, weight_tol*2, height, height_tol*2, sex=None)
    if patients_df.empty:
        print("  ✗ Sem resultados.")
        sys.exit(1)

    print(f"  → {len(patients_df)} paciente(s) encontrado(s)")
    pids = patients_df["patient_id"].tolist()
    closest_pid, closest_dist = find_closest_patient(patients_df, target)
    print(f"  → Paciente mais próximo: ID={closest_pid}  (dist={closest_dist:.3f})")

    # [2] V6.1 — PARÂMETROS BIOGEARS + .cfg AUTOMÁTICO (logo após a busca)
    print("\n[2/5] Extraindo parâmetros fisiológicos e gerando o .cfg do BioGears...")
    if CFG_SOURCE == "proximo":
        params_df = patients_df[patients_df["patient_id"] == closest_pid]
    else:
        params_df = patients_df
    biogears_params = extract_patient_params(conn, params_df, target)

    provenance = dict(
        db_path         = db_path,
        tolerances      = tolerances_used,
        search_fallback = search_fallback,
        sex_counts      = params_df["sex"].value_counts().to_dict(),
        closest_pid     = closest_pid,
        closest_dist    = closest_dist,
        cfg_source      = CFG_SOURCE,
        patient_ids     = params_df["patient_id"].tolist(),
    )
    write_biogears_cfg(biogears_params, cfg_dir, provenance, runtime_dir=biogears_runtime_dir)

    # Guardar JSON (opcional, como antes)
    if ask_yes_no("\n  Guardar parâmetros BioGears em JSON?", default=True):
        export_biogears_params(biogears_params, out_dir)

    # [3] Sensores
    print("\n[3/5] Carregando dados de sensores...")
    sensor_data = {}
    for sk, cfg in SENSORS_CONFIG.items():
        df = load_sensor_data(conn, pids, cfg["pattern"], cfg.get("exclude"))
        if not df.empty:
            sensor_data[sk] = df
            print(f"  ✓ {cfg['label']:20s} — {len(df):>8,} linhas")
        else:
            print(f"  ⚠ {cfg['label']:20s} — sem dados")

    if "heart_rate" not in sensor_data:
        print("  ✗ Sem dados de Heart Rate — necessário.")
        sys.exit(1)

    known_activities = sorted(sensor_data["heart_rate"]["activity"].unique())

    # [4] Treinar modelos ML
    print("\n[4/5] Treinando modelos ML...")
    ml_results_all = {}
    for sk, df in sensor_data.items():
        cfg     = SENSORS_CONFIG[sk]
        feat_df = build_features(patients_df, df)
        acts    = sorted(df["activity"].unique())
        results = {}
        ok = fail = 0
        for activity in acts:
            res = predict_signal_ml(feat_df, target, activity)
            results[activity] = res
            if res: ok += 1
            else:   fail += 1
        ml_results_all[sk] = results
        print(f"  {cfg['label']:20s} — ✓ {ok:3d}  |  ✗ {fail:3d}")

    conn.close()

    # [5] Loop de geração de resultados
    print(f"\n[5/5] Pronto — {len(sensor_data)} sensores activos!")
    print("═"*60)

    while True:
        print()
        if not ask_yes_no("  Gerar resultados para uma sequência de atividades?", default=True):
            break

        sequence = ask_sequence(known_activities, std_met_table)
        all_acts = list(dict.fromkeys(a for a, _ in sequence))

        resolved_all = {sk: {} for sk in sensor_data}
        print("\n  Sensores estimados por atividade:")
        for act in all_acts:
            parts = []
            for sk in sensor_data:
                res = resolve_sensor_for_activity(
                    sk, act, known_activities,
                    ml_results_all.get(sk, {}),
                    std_met_table, met_db_table, target
                )
                resolved_all[sk][act] = res
                cfg = SENSORS_CONFIG[sk]
                parts.append(f"{cfg['label']}={res['anchor']:.1f}{cfg['unit']}")
            print(f"    {act:42s}  {' | '.join(parts)}")

        total = sum(d for _, d in sequence)
        print(f"\n  Duração total: {total}s  |  A construir séries temporais...")

        df_out = build_full_timeline(
            sequence=sequence, resolved_all=resolved_all,
            sensor_data=sensor_data, known_activities=known_activities,
            closest_patient_id=closest_pid,
        )
        save_csv(df_out, target, out_dir)
        print(f"  Colunas: {list(df_out.columns)}")

    print(f"\n  ✅ Concluído!\n" + "═"*60 + "\n")


if __name__ == "__main__":
    main()