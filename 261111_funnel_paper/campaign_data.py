"""Campaign score tables, so a figure cell can stand on its own.

`load_benchmark()`, `load_pdl1()` and `load_pd1()` rebuild exactly the `long`,
`camp` and `pd1c` frames the Figure 2 cells construct inline: one row per
design, target and method, with

    Design  target  Experimental  Type  method  score  y  rank

for the two campaigns, and

    design  target  Type  method  score  y  rank

for the benchmark, whose design column is lower case and which has no
experimental-label column.

`score` is oriented higher-is-better for every method (MD carries -deltaG), so
the bottleneck of an orthologue pair is always the minimum. Replicas and seeds
are averaged before anything else, as the protocol specifies.

`load_af2()` adds the campaign AF2 i_pTM tables in the same shape, so the
Figure 2 and Figure 3 cells read them from one place. `bottleneck()` collapses
an orthologue pair to its worse half, which is the cross-reactive conjunction
the Figure 3 cells all score.

`PAL_FAMILIES3` is the three-shade paper palette, kept here so the Colors cell
and every figure cell that imports it share one definition.

The campaign loaders duplicate the logic in the Figure 2b and 2c cells, which
still build `camp` and `pd1c` inline. If one changes, change the other, or
point those cells here too. `load_benchmark()` and the Figure 2a cells are in
the same relationship.
"""
from pathlib import Path

import numpy as np
import pandas as pd

PDL1 = Path('/Users/roessner/Documents/PostDoc/Data/261107_funnel_pdl1_reprediction')
PD1  = Path('/Users/roessner/Documents/PostDoc/Data/261111_reprediction_PD1_designs_LN')

PREDICTORS = ["AF3", "ESMFold2", "Protenix-v2", "OpenDDE"]
METHODS    = ["MD"] + PREDICTORS
TARGETS    = ["human", "mouse"]
COLS       = ['Design', 'target', 'Experimental', 'Type', 'method', 'score']


# --- paper palette -------------------------------------------------------
# families: green - red - grey - blue, each dark -> light
PAL_FAMILIES3 = {
    'green': ['#47624E', '#7E9E85', '#B4C7B0'],
    'red':   ['#5E2F42', '#9A5E72', '#C89FB0'],
    'grey':  ['#4B535A', '#8A9299', '#C4CACF'],   # cool slate-grey
    'blue':  ['#3B5570', '#6E8BA8', '#AEC0D2'],
}


def _finish(df):
    df = df.copy()
    df['y']    = (df.Type == 'binder').astype(int)
    df['rank'] = df.groupby(['method', 'target'])['score'].rank(pct=True)
    return df


# --- PD-L1 ---------------------------------------------------------------
PDL1_DIR = {"AF3": "AF3_repredict", "ESMFold2": "ESMFold2_repredict",
            "Protenix-v2": "Protenix-v2_repredict", "OpenDDE": "OpenDDE_repredict"}
PDL1_SUB = {"human": "hPDL1", "mouse": "mPDL1"}


def load_pdl1():
    """The PD-L1 campaign: 27 designs against both orthologues."""
    anno = pd.read_csv(PDL1 / 'experimental_labels.csv')

    def binary(df):
        """binder = bound this target ('both' or this species); drops 'unknown'."""
        df = df.merge(anno, how='left', on='Design')
        df = df[df.Experimental != 'unknown'].copy()
        df['Type'] = np.select(
            [df.Experimental.eq('none'),
             df.Experimental.eq('both'),
             df.Experimental.eq(df.target)],
            ['decoy', 'binder', 'binder'], default='decoy')
        return df

    md = pd.read_pickle(PDL1 / 'deltaG_labled.pkl')
    md = md[md.Experimental != 'unknown']
    md = md.groupby(['Design', 'target', 'Experimental'], as_index=False).agg(
        deltaG=('deltaG', 'mean'))                    # protocol: mean over replicas
    md['Type'] = np.select(
        [md.Experimental.eq('none'),
         md.Experimental.eq('both'),
         md.Experimental.eq(md.target)],
        ['decoy', 'binder', 'binder'], default='decoy')
    md = md.assign(method='MD', score=-md.deltaG)

    def iptm(name):
        d = pd.concat(
            [pd.read_csv(PDL1 / PDL1_DIR[name] / PDL1_SUB[t] / 'output.csv')[['ID', 'iptm']]
               .groupby('ID', as_index=False).agg(iptm=('iptm', 'mean'))   # mean over seeds
               .rename(columns={'ID': 'Design'}).assign(target=t)
             for t in TARGETS], ignore_index=True)
        return binary(d).assign(method=name, score=lambda x: x.iptm)

    return _finish(pd.concat([md[COLS]] + [iptm(m)[COLS] for m in PREDICTORS],
                             ignore_index=True))


# --- PD-1 ----------------------------------------------------------------
# Label convention from the PD-1 Monitor notebook: the natural-ligand control is
# not a design, sticky designs count as non-binding, and a borderline call is
# dropped only from the target it is borderline for.
PD1_DIR     = {m: m for m in PREDICTORS}
PD1_SUB     = {"human": "hPD1", "mouse": "mPD1"}
PD1_CONTROL = 'Positive control (natural ligand)'
PD1_EXP = {'Cross-reactive': 'both', 'Human-specific': 'human',
           'Mouse-specific': 'mouse', 'Non-binding': 'none',
           'Likely nonspecific/sticky': 'none', 'Non-binding (no MuPD-1 data)': 'none',
           'Borderline (weak human trend)': 'unknown',
           'Borderline (weak mouse trend)': 'unknown'}
PD1_BINDER = {'human': {'Cross-reactive', 'Human-specific'},
              'mouse': {'Cross-reactive', 'Mouse-specific'}}
PD1_DROP   = {'human': {'Borderline (weak human trend)'},
              'mouse': {'Borderline (weak mouse trend)', 'Non-binding (no MuPD-1 data)'}}


def load_pd1():
    """The PD-1 campaign, restricted to the 39 designs that carry a funnel dG."""
    summ = (pd.read_csv(PD1 / 'PD1_duo_DesignSummary.csv', sep=';', decimal=',')
              .rename(columns={'EPFL Name': 'Design'}))
    summ = summ[summ.Classification != PD1_CONTROL].copy()
    summ['Experimental'] = summ.Classification.map(PD1_EXP)
    anno = summ[['Design', 'Experimental']]
    long = pd.concat([
        pd.DataFrame({'Design': s.Design, 'target': t,
                      'Type': np.where(s.Classification.isin(PD1_BINDER[t]),
                                       'binder', 'decoy')})
        for t in TARGETS for s in [summ[~summ.Classification.isin(PD1_DROP[t])]]
    ], ignore_index=True)

    def binary(df):
        return df.merge(long, on=['Design', 'target'], how='inner') \
                 .merge(anno, on='Design', how='left')

    def md_one(path, target):
        d = pd.read_csv(path, index_col=0)
        d['Design'] = d.binder.str.replace(r'_m$', '', regex=True)   # mouse names carry _m
        return d.assign(target=target)[['Design', 'target', 'deltaG']]

    md = pd.concat([md_one(PD1 / 'PD1_Human_deltaG.csv', 'human'),
                    md_one(PD1 / 'PD1_Mouse_deltaG.csv', 'mouse')], ignore_index=True)
    designs = set(md.Design)                          # MD covers 39 of the 95 designs
    md = md.groupby(['Design', 'target'], as_index=False).agg(
        deltaG=('deltaG', 'mean'))                    # protocol: mean over replicas
    md = binary(md).assign(method='MD')
    md['score'] = -md.deltaG

    def iptm(name):
        """3 seeds per design, averaged, as for PD-L1. Only output.csv is read."""
        d = pd.concat(
            [pd.read_csv(PD1 / PD1_DIR[name] / PD1_SUB[t] / 'output.csv')[['ID', 'iptm']]
               .groupby('ID', as_index=False).agg(iptm=('iptm', 'mean'))
               .rename(columns={'ID': 'Design'}).assign(target=t)
             for t in TARGETS], ignore_index=True)
        d = d[d.Design.isin(designs)]                 # same design set as MD
        return binary(d).assign(method=name, score=lambda x: x.iptm)

    return _finish(pd.concat([md[COLS]] + [iptm(m)[COLS] for m in PREDICTORS],
                             ignore_index=True))


# --- published BindCraft benchmark ---------------------------------------
BENCH            = Path('/Users/roessner/Documents/PostDoc/Data/260828_bindcraft_binders_reprediction')
BENCH_TARGETS    = ["BBF-14", "IFNAR2", "DerF7", "DerF21"]
BENCH_PREDICTORS = {"AF3": "AF3", "ESMFold2": "ESMFold2",
                    "Protenix_v2": "Protenix-v2", "OpenDDE": "OpenDDE"}
BENCH_SUB        = {"BBF-14": "BBF-14_noMSA", "IFNAR2": "IFNAR2",
                    "DerF7": "DerF7", "DerF21": "DerF21"}
BENCH_EXCLUDE    = {"BBF-14_b5", "BBF-14_b7"}        # His-tag at the interface
BENCH_COLS       = ['design', 'target', 'Type', 'method', 'score']


def _bench_sub(pdir, target):
    """BBF-14 was run with a template for everything except ESMFold2."""
    if target == "BBF-14" and pdir != "ESMFold2":
        return "BBF-14_noMSA_template"
    return BENCH_SUB[target]


def load_benchmark():
    """The 27 published BindCraft designs, restricted to those with MD data."""
    labels = pd.concat(
        [pd.read_csv(BENCH / f"{t}.csv").rename(columns={"Design": "design"})
           .assign(target=t)[["target", "design", "Type"]]
         for t in BENCH_TARGETS], ignore_index=True)

    res = pd.concat(
        [pd.read_csv(BENCH / pdir / _bench_sub(pdir, t) / "output.csv")
           .groupby("ID", as_index=False)["iptm"].mean()      # mean over the 3 seeds
           .rename(columns={"ID": "design"}).assign(predictor=pname, target=t)
         for pdir, pname in BENCH_PREDICTORS.items() for t in BENCH_TARGETS],
        ignore_index=True).merge(labels, on=["target", "design"], how="left")

    md = pd.read_pickle(BENCH / "deltaG.pkl").rename(columns={"binder": "design"})
    md["Type"]   = md["batch"].map({"binders": "binder", "decoys": "decoy"})
    md["target"] = md["design"].apply(
        lambda s: next((t for t in BENCH_TARGETS if t in s), np.nan))
    md = md[np.isfinite(md["deltaG"])]
    md = md.groupby(["design", "target", "Type"], as_index=False)["deltaG"].mean()

    res = res[~res.design.isin(BENCH_EXCLUDE)].reset_index(drop=True)
    md  = md[~md.design.isin(BENCH_EXCLUDE)].reset_index(drop=True)
    res = res[res.design.isin(set(md["design"]))].reset_index(drop=True)   # MD's design set

    return _finish(pd.concat([
        md.assign(method="MD", score=-md["deltaG"])[BENCH_COLS],
        res.rename(columns={"predictor": "method"})
           .assign(score=lambda d: d["iptm"])[BENCH_COLS],
    ], ignore_index=True))


# --- AF2 on the two campaigns --------------------------------------------
# Our own AF2 runs, one table per campaign and orthologue. These are not the
# published BindCraft Average_i_pTM values, which cover the benchmark only and
# are read straight from the supplementary table by the Figure 2 cell.
AF2_CSV = {
    "PD-L1": {"human": PDL1 / "AF2_repredict" / "hPDL1.csv",
              "mouse": PDL1 / "AF2_repredict" / "mPDL1.csv"},
    "PD-1":  {"human": PD1  / "AF2"           / "scores_hPD1.csv",
              "mouse": PD1  / "AF2"           / "scores_mPD1.csv"},
}


def load_af2(campaign, labels):
    """AF2 i_pTM for one campaign, shaped like that campaign's own frame.

    `labels` is what load_pdl1() or load_pd1() returned: it supplies the design
    set and the experimental labels. i_pTM is averaged over the models AF2
    wrote, as the other predictors are averaged over their seeds.

    The join is an inner one, so a design the AF2 table does not carry drops
    out silently rather than raising. An earlier PD-L1 run covered only the
    species each mono design was built for, which is exactly how that goes
    unnoticed, so compare the row count against `labels` before trusting it.
    """
    ref = labels.loc[labels.method == METHODS[0],
                     ['Design', 'target', 'Experimental', 'Type']]
    out = []
    for t, path in AF2_CSV[campaign].items():
        a = (pd.read_csv(path).groupby('Design', as_index=False)
               .agg(score=('i_pTM', 'mean')))
        out.append(ref[ref.target == t].merge(a, on='Design', how='inner'))
    return _finish(pd.concat(out, ignore_index=True).assign(method='AF2')[COLS])


# --- the cross-reactive conjunction --------------------------------------
POS, NEG = "cross-reactive", "single/none"


def bottleneck(df):
    """One row per design and method: the worse of its two orthologues.

    A cross-reactive requirement is a conjunction, so binding one species well
    and the other not at all has to fail it, and the minimum over the pair is
    the quantity that says so. Every score here is oriented higher-is-better,
    which is what makes the minimum the right end to take.

    A design missing either orthologue for a method drops out, so compare the
    row count against the design set before trusting it.
    """
    w = df.pivot_table(index=["Design", "method"], columns="target",
                       values=["score", "y"])
    w.columns = [f"{a}_{b}" for a, b in w.columns]
    w = w.dropna().reset_index()
    w["value"] = w[[f"score_{t}" for t in TARGETS]].min(axis=1)
    w["group"] = np.where((w.y_human > 0) & (w.y_mouse > 0), POS, NEG)
    return w


def load_campaigns():
    """[(label, frame), ...] in figure order."""
    return [("PD-L1", load_pdl1()), ("PD-1", load_pd1())]
