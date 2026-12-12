"""Calculate exploratory risk-ratio E-values from verified archived summaries."""

from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import pandas as pd

from followup_logic import e_value

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def main():
    archive = ROOT / 'Perioperative_Medicine_Revision_Evidence_20261208_v3.zip'
    with ZipFile(archive) as z:
        primary = pd.read_csv(BytesIO(z.read('archived_aggregate/S2r2_02_cluster_bootstrap_summary.csv')))
        focus = pd.read_csv(BytesIO(z.read('Perioperative_Medicine_Focused_Bootstrap_Results_20261206.csv')))
    rows = []
    for row in primary[primary.estimand.eq('RR')].itertuples():
        rows.append((row.database, 'V10_original', row.point_estimate, row.ci_lower_95, row.ci_upper_95))
    for row in focus[focus.analysis.isin(['available_original', 'available_expanded'])].itertuples():
        rows.append(('MIMIC', row.analysis, row.RR, row.RR_lower, row.RR_upper))
    output = []
    for database, name, rr, low, high in rows:
        point, bound = e_value(rr, low, high)
        output.append(dict(database=database, analysis=name, RR=rr, RR_lower=low, RR_upper=high,
                           E_value_point=point, E_value_nearest_bound=bound))
    table = pd.DataFrame(output)
    table.to_csv(HERE / 'unmeasured_confounding_evalues_aggregate.csv', index=False)
    print(table.to_string(index=False))


if __name__ == '__main__':
    main()
