"""ToxCast / Tox21 bioactivity of the MC candidates proposed by the GBA framework (Methods 2.5, Tab. S8).

1. candidates   the compounds named in the article (scores in data/results_tables/GBA_EDList*_scores_*.csv)
2. identifiers  InChIKey / CAS from our data; PubChem CID and DTXSID via PubChemPy (1.0.5)
3. CompTox      ToxCast/Tox21 bioactivity (invitrodb, hit call >= 0.9) and ToxValDB in vivo records
                (mentions of the mammary gland) through the CTX API
4. Tab. S8      per-compound summary over the key-characteristic panels (ER, steroidogenesis, DNA damage,
                breast cell lines) and the AR / AhR / PR-GR groups

Needs a CompTox CTX API key in the environment (never store it in a file):
    export CTX_API_KEY=...
Run:  python3 candidates_toxicity.py
Raw API responses are cached in data_cache/ctx/, so the script re-runs offline once the cache is filled.
Outputs (results/): candidate_identifiers.csv, bioactivity_long.csv, bioactivity_summary.csv, Tab_S8.{csv,xlsx}
"""
import json
import os
import re
import time
from pathlib import Path

import pandas as pd
import pubchempy as pcp
import requests

ROOT = Path(__file__).resolve().parents[2]
CACHE = Path(__file__).parent / "data_cache" / "ctx"; CACHE.mkdir(parents=True, exist_ok=True)
OUT = Path(__file__).parent / "results"; OUT.mkdir(exist_ok=True)

CTX = "https://comptox.epa.gov/ctx-api"
KEY = os.environ.get("CTX_API_KEY")

# Candidates of the paper: the five in the abstract + 4-MBC (Discussion). Matched on the
# "Name and abbreviation" column of the EDList score tables.
CANDIDATES = ["Clofentezine", "3-methylpyrazole", "Resorcinol", "(BHA)", "Thiabendazole", "(4-MBC)"]

# Assay endpoint families (aenm prefixes), as in the Methods of the revision
PANELS = {
    "ER": r"^(ATG_(ERE_CIS|ERa_TRANS|hERa_XSP\d|hERb_XSP\d)|NVS_NR_hER\b|OT_ER_|OT_ERa|TOX21_ER[ab]_|ACEA_ER_)",
    "AR": r"^(ATG_(AR_TRANS|hAR_XSP\d)|NVS_NR_hAR\b|OT_AR_|TOX21_AR_|ACEA_AR_)",
    "AhR": r"^(ATG_Ahr_CIS|TOX21_AhR)",
    "PR/GR": r"^(TOX21_PR_|NVS_NR_hPR\b|TOX21_GR_|NVS_NR_hGR\b)",
    "Steroidogenesis": r"^(CEETOX_H295R_|TOX21_Aromatase|NVS_ADME_hCYP19)",
    "DNA damage": r"^(APR_HepG2_(P-H2AX|p53Act)|ATG_p53|TOX21_p53_|TOX21_ATAD5|TOX21_DT40|TOX21_H2AX)",
}
NAMES = {"3-methylpyrazole": "3-Methylpyrazole"}   # display names for the table
KEY_PANELS = ["ER", "Steroidogenesis", "DNA damage"]   # key characteristics, Kay et al. 2024
HIT = 0.9   # invitrodb v4: hit call (hitc) is continuous in [0, 1]; >= 0.9 is an active call


# ---------------------------------------------------------------- 1-2. identifiers
def candidates():
    frames = [pd.read_csv(ROOT / f"data/results_tables/GBA_EDList{i}_scores_cluster_centroids_cosine_pca.csv")
              for i in (1, 2)]
    ed = pd.concat(frames, ignore_index=True)
    rows = []
    for c in CANDIDATES:
        hit = ed[ed["Name and abbreviation"].str.contains(c, case=False, regex=False)]
        assert len(hit) == 1, f"{c}: {len(hit)} matches"
        r = hit.iloc[0]
        rows.append({"candidate": c.strip("()"), "name": r["Name and abbreviation"], "score": r["score"],
                     "predicted": r["predicted"], "InChIKey": r["InChIKey"],
                     "CAS": [x.strip() for x in str(r["CAS no."]).split(",")]})
    return pd.DataFrame(rows)


def dtxsid_of(compound):
    return next((s for s in compound.synonyms if re.fullmatch(r"DTXSID\d+", s)), None)


def pubchem(inchikey, cas):
    """CID, SMILES and DTXSID (listed among the PubChem synonyms): InChIKey first, then each CAS."""
    cs = pcp.get_compounds(inchikey, "inchikey")
    out = {"CID": cs[0].cid, "SMILES": cs[0].smiles, "DTXSID": dtxsid_of(cs[0])} if cs else {}
    for n in cas:                       # fallback: the InChIKey record may lack the DTXSID
        if out.get("DTXSID"):
            break
        for c in pcp.get_compounds(n, "name"):
            out.setdefault("CID", c.cid); out.setdefault("SMILES", c.smiles)
            out["DTXSID"] = dtxsid_of(c)
            if out["DTXSID"]:
                break
    return out


def identifiers():
    df = candidates()
    ids = pd.DataFrame([pubchem(k, c) for k, c in zip(df.InChIKey, df.CAS)])
    df = pd.concat([df, ids], axis=1)

    df["CAS"] = df.CAS.str.join(", ")
    return df


# ---------------------------------------------------------------- 4. CompTox CTX API
def ctx(path, arg=""):
    """GET one CTX endpoint (retried: the server sometimes drops the connection), cached as JSON."""
    f = CACHE / f"{path.replace('/', '_')}_{arg}.json"
    if not f.exists():
        for i in range(5):
            try:
                r = requests.get(f"{CTX}/{path}/{arg}", headers={"x-api-key": KEY, "accept": "application/json"},
                                 timeout=180)
                break
            except requests.ConnectionError:
                time.sleep(5 * (i + 1))
        else:
            raise RuntimeError(f"CTX unreachable: {path}/{arg}")
        r.raise_for_status() if r.status_code != 404 else None
        f.write_text(json.dumps([] if r.status_code == 404 else r.json()))
    return json.loads(f.read_text())


def bioactivity(df):
    """One row per (compound, assay endpoint): hit call and AC50 (uM), with the assay annotation.

    The raw data are one row per sample (spid); the most active sample is kept per endpoint.
    """
    ann = pd.DataFrame(ctx("bioactivity/assay"))[
        ["aeid", "assayComponentEndpointName", "cellShortName", "tissue", "intendedTargetFamily", "burstAssay"]]
    ann["aeid"] = ann.aeid.astype(int)
    rows = []
    for _, c in df.iterrows():
        d = pd.DataFrame(ctx("bioactivity/data/search/by-dtxsid", c.DTXSID))
        if d.empty:
            continue
        d["ac50"] = d.mc5Param.map(lambda p: p.get("ac50") if isinstance(p, dict) else None)
        d = (d[["aeid", "hitc", "ac50"]].sort_values("hitc", ascending=False)
             .drop_duplicates("aeid").merge(ann, on="aeid", how="left"))
        d.insert(0, "candidate", c.candidate)
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


def summarise(df, bio):
    """Tested / active endpoints per panel and lowest active AC50 (uM); CompTox cytotoxicity burst."""
    bio["active"] = bio.hitc >= HIT
    out = []
    for _, c in df.iterrows():
        g = bio[bio.candidate == c.candidate]
        tot = (ctx("bioactivity/data/summary/search/by-dtxsid", c.DTXSID) or [{}])[0]
        row = {"candidate": c.candidate, "endpoints": len(g), "active": int(g.active.sum()),
               "hit_rate": round(g.active.mean(), 3),
               "cytotox median (uM)": tot.get("cytotoxMedianUm"), "cytotox lower (uM)": tot.get("cytotoxLowerUm")}
        for p, rx in PANELS.items():
            s = g[g.assayComponentEndpointName.str.match(rx, na=False)]
            row[f"{p} active/tested"] = f"{int(s.active.sum())}/{len(s)}"
            row[f"{p} min AC50 (uM)"] = round(s.loc[s.active, "ac50"].min(), 2) if s.active.any() else None
        # mammary relevance, from ToxCast/Tox21 only: the key-characteristic panels of Kay et al.
        # (ER, steroidogenesis, DNA damage) and the assays run in breast cell lines
        # (MCF7, VM7, T47D, MDA-kb2): no assay / tested but inactive / active
        for p in KEY_PANELS:
            a, n = (int(x) for x in row[f"{p} active/tested"].split("/"))
            row[f"{p} status"] = "no assay" if n == 0 else ("active" if a else "inactive")
        b = g[g.tissue == "breast"]
        row["Breast-cell active/tested"] = f"{int(b.active.sum())}/{len(b)}"
        row["Breast-cell min AC50 (uM)"] = round(b.loc[b.active, "ac50"].min(), 2) if b.active.any() else None
        out.append(row)
    return pd.DataFrame(out)


def toxval_mammary(ids):
    """In vivo records of CompTox (ToxValDB): number of records mentioning mammary gland / breast."""
    out = {}
    for _, c in ids.iterrows():
        recs = ctx("hazard/toxval/search/by-dtxsid", c.DTXSID)
        out[c.candidate] = (sum(any(w in json.dumps(r).lower() for w in ("mammary", "breast")) for r in recs),
                            len(recs))
    return out


def table_s8(ids, summ):
    """Supplementary table: one row per candidate, cells formatted as 'active/tested (lowest AC50 uM)'."""
    d = summ.set_index("candidate")
    tv = toxval_mammary(ids)

    def cell(r, p, status=False):
        a, n = (int(x) for x in r[f"{p} active/tested"].split("/"))
        if n == 0:
            return "n.a."
        txt = f"{a}/{n}" + (f" ({r[f'{p} min AC50 (uM)']:.1f} \u00b5M)" if a else "")
        return f"{'active' if a else 'inactive'}: {txt}" if status else txt

    rows = []
    for _, c in ids.iterrows():
        r = d.loc[c.candidate]
        row = {"Compound (DTXSID)": f"{NAMES.get(c.candidate, c.candidate)} ({c.DTXSID})",
               "GBA score": f"{c.score:.3f}"}
        if r.endpoints == 0:
            row["Endpoints tested (active)"] = "no ToxCast/Tox21 data"
            row.update({k: "n.a." for k in ["ER", "Steroidogenesis", "DNA damage", "AR", "AhR", "PR/GR",
                                            "Breast cell lines", "Cytotoxicity lower / median (uM)"]})
        else:
            row["Endpoints tested (active)"] = f"{int(r.endpoints)} ({int(r.active)})"
            for p in ["ER", "Steroidogenesis", "DNA damage"]:
                row[p] = cell(r, p, status=True)
            for p in ["AR", "AhR", "PR/GR"]:
                row[p] = cell(r, p)
            a, n = (int(x) for x in r["Breast-cell active/tested"].split("/"))
            row["Breast cell lines"] = f"{a}/{n}" + (f" ({r['Breast-cell min AC50 (uM)']:.1f} \u00b5M)" if a else "")
            row["Cytotoxicity lower / median (uM)"] = " / ".join(f"{v:,.0f}" if v >= 100 else f"{v:.1f}"
                                                                  for v in (r["cytotox lower (uM)"], r["cytotox median (uM)"]))
        row["ToxValDB records on mammary gland / total"] = f"{tv[c.candidate][0]}/{tv[c.candidate][1]}"
        rows.append(row)
    return pd.DataFrame(rows)


def fill_dtxsid(df):
    """DTXSID still missing after PubChem (e.g. 4-MBC): ask the CompTox chemical search by CAS."""
    for i, c in df[df.DTXSID.isna()].iterrows():
        for n in c.CAS.split(", "):
            hits = ctx("chemical/search/equal", n)
            if hits:
                df.loc[i, "DTXSID"] = hits[0]["dtxsid"]
                break
    return df


if __name__ == "__main__":
    ids = identifiers()
    ids.to_csv(OUT / "candidate_identifiers.csv", index=False)
    print(ids[["candidate", "CAS", "InChIKey", "CID", "DTXSID", "predicted"]].to_string(index=False))

    if not KEY:
        raise SystemExit("\nNo CTX_API_KEY in the environment: identifiers written, CompTox step skipped.")
    ids = fill_dtxsid(ids)
    ids.to_csv(OUT / "candidate_identifiers.csv", index=False)
    assert ids.DTXSID.notna().all(), ids[ids.DTXSID.isna()].candidate.tolist()
    bio = bioactivity(ids)
    bio.to_csv(OUT / "bioactivity_long.csv", index=False)
    summ = summarise(ids, bio)
    summ.to_csv(OUT / "bioactivity_summary.csv", index=False)
    print("\n", summ.T.to_string())
    tab = table_s8(ids, summ)
    tab.to_csv(OUT / "Tab_S8.csv", index=False)
    tab.to_excel(OUT / "Tab_S8.xlsx", index=False)
    print("\nTab. S8:\n", tab.to_string(index=False))
