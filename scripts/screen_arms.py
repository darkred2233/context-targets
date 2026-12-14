"""Shared experimental-arm aggregation for the sensitivity and parental analyses."""

import pandas as pd

from immune_audit_common import legacy, z


def build_arm_matrix(wide, core, dm_z):
    cols, arms = {}, []
    for (context, st, m), g in core.groupby(
        ["refined_context", "study_id", "model_key"]
    ):
        key = f"{context}__{st}__{m}"
        v = z(wide[g.screen_id].mean(axis=1))
        cols[key] = legacy.resid_intrinsic(v, dm_z)[0]
        arms.append(
            dict(
                key=key,
                context=context,
                study=st,
                model=m,
                species=g.species.iloc[0],
                n_screens=len(g),
                block=f"{st}|{m}",
            )
        )
    am = pd.DataFrame(arms)
    return pd.DataFrame(cols)[am.key], am
