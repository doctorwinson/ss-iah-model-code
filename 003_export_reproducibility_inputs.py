"""Build isolated extraction tables and export every private input needed by R.

Requires psycopg2. Authentication uses PGHOST, PGPORT, PGUSER, and PGPASSWORD
or libpq's password file. Patient-level exports must remain access controlled.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import psycopg2


def export_query(conn, query, destination):
    with conn.cursor() as cur, destination.open('w', encoding='utf-8', newline='') as out:
        cur.copy_expert(f'COPY ({query}) TO STDOUT WITH CSV HEADER', out)


def queries(source, schema):
    mimic = source == 'mimic'
    prefix = 'mimic' if mimic else 'eicu'
    key = 'stay_id' if mimic else 'patientunitstayid'
    base = f'{schema}.{prefix}_ss_iah_septic_shock_24h'
    index = f'{schema}.{prefix}_ss_iah_index_icu'
    final = f'{schema}.{prefix}_final_model_dataset'
    outcome = f'{schema}.{prefix}_ss_iah_outcome_24_72h'
    stem = 'mimiciv' if mimic else 'eicu'
    where = '1=1'
    flow = []
    def step(label, condition):
        nonlocal where
        where += ' AND ' + condition
        flow.append(f"SELECT '{label}' AS step,count(*)::bigint AS n FROM {base} s WHERE {where}")
    step('adult_first_icu_los_ge_24h' if mimic else 'adult_first_icu_within_hospitalization_los_ge_24h', 'TRUE')
    step('suspected_infection_24h' if mimic else 'suspected_infection_proxy_24h', 'suspected_infection_flag=1')
    step('suspected_infection_and_sofa_ge_2' if mimic else 'suspected_infection_and_sofa_proxy_ge_2', 'sofa_ge_2_flag=1')
    step('plus_vasopressor_24h', 'vasopressor_shock_flag=1')
    step('plus_lactate_gt_2_24h', 'lactate_gt2_flag=1')
    flow.append(f"SELECT 'excluded_missing_baseline_sodium',count(*) FROM {base} s WHERE {where} AND baseline_sodium IS NULL")
    flow.append(f"SELECT 'excluded_baseline_hypernatremia',count(*) FROM {base} s WHERE {where} AND baseline_sodium IS NOT NULL AND baseline_hypernatremia_24h_flag=1")
    step('baseline_nonhypernatremia', 'baseline_sodium IS NOT NULL AND baseline_hypernatremia_24h_flag=0')
    flow.append(f"SELECT 'excluded_no_followup_sodium_24_72h',count(*) FROM {base} s JOIN {outcome} o USING({key}) WHERE {where} AND o.sodium_measured_24_72h_flag=0")
    if mimic:
        flow.append(f"SELECT 'excluded_ambiguous_temporal_split_after_followup',count(*) FROM {base} s JOIN {outcome} o USING({key}) JOIN {schema}.mimic_ss_iah_time_split t USING({key}) WHERE {where} AND o.sodium_measured_24_72h_flag=1 AND t.time_split='exclude_ambiguous'")
        flow.append(f"SELECT 'final_model_dataset',count(*) FROM {final}")
        for label, value in [('train','train'),('internal_temporal_validation','internal_temporal_val'),('out_of_time_validation','out_of_time_val')]:
            flow.append(f"SELECT '{label}',count(*) FROM {final} WHERE time_split='{value}'")
    else:
        flow.append(f"SELECT 'final_external_validation_dataset',count(*) FROM {final}")
    if mimic:
        labs = f"""SELECT f.icu_stay_id,EXTRACT(EPOCH FROM(l.charttime-i.intime))/3600.0 AS hours
            FROM {final} f JOIN {index} i ON i.stay_id=f.icu_stay_id
            JOIN mimiciv_hosp.labevents l ON l.hadm_id=i.hadm_id
            JOIN mimiciv_hosp.d_labitems d USING(itemid)
            WHERE lower(d.label)='sodium' AND lower(d.fluid)='blood' AND l.valuenum>0
            AND l.charttime>i.intime+interval '24 hours'
            AND l.charttime<=LEAST(i.intime+interval '72 hours',i.outtime)"""
    else:
        labs = f"""SELECT f.icu_stay_id,l.labresultoffset/60.0 AS hours
            FROM {final} f JOIN {index} i ON i.patientunitstayid=f.icu_stay_id
            JOIN eicu_icu.lab l ON l.patientunitstayid=f.icu_stay_id
            WHERE lower(l.labname)='sodium' AND l.labresult>0 AND l.labresultoffset>1440
            AND l.labresultoffset<=LEAST(4320,i.unitdischargeoffset)"""
    monitor = f"""WITH labs AS ({labs}), counts AS (
        SELECT icu_stay_id,count(*) AS sodium_followup_n,
        count(*) FILTER(WHERE hours<=48) AS sodium_24_48_n,
        count(*) FILTER(WHERE hours>48) AS sodium_48_72_n FROM labs GROUP BY 1)
        SELECT f.source_db,f.icu_stay_id,f.time_split,f.iah_24_72h_flag,f.full_followup_72h_flag,
        c.sodium_followup_n,c.sodium_24_48_n,c.sodium_48_72_n,
        CASE WHEN c.sodium_24_48_n>0 AND c.sodium_48_72_n>0 THEN 1 ELSE 0 END AS daily_sodium_monitoring_flag
        FROM {final} f JOIN counts c USING(icu_stay_id) ORDER BY icu_stay_id"""
    return {
        'mimiciv_analysis_dataset_primary.csv' if mimic else 'eicu_analysis_dataset_external_validation.csv': f'SELECT * FROM {final} ORDER BY icu_stay_id',
        f'{stem}_cohort_flow_counts.csv': ' UNION ALL '.join(flow),
        f'{stem}_followup_sodium_monitoring_derived.csv': monitor,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source', choices=['mimic','eicu'], required=True)
    parser.add_argument('--database', required=True)
    parser.add_argument('--schema', default='bdmcc')
    parser.add_argument('--output-dir', type=Path, required=True)
    parser.add_argument('--rebuild', action='store_true')
    args = parser.parse_args()
    if not re.fullmatch('[a-z][a-z0-9_]*',args.schema):
        raise ValueError('Use a lowercase PostgreSQL schema identifier')
    args.output_dir.mkdir(parents=True, exist_ok=True)
    conn = psycopg2.connect(dbname=args.database, host=os.environ.get('PGHOST','localhost'),
        user=os.environ.get('PGUSER','postgres'), application_name='ssiah_code_audit')
    name = '01_build_mimiciv_v31_analysis_dataset.sql' if args.source=='mimic' else '02_build_eicu_external_validation_dataset.sql'
    sql_path = Path(__file__).resolve().parent / name
    if args.rebuild:
        sql = sql_path.read_text(encoding='utf-8-sig').replace('bdmcc',args.schema)
        with conn.cursor() as cur:
            print('Building',args.source,args.schema,flush=True)
            cur.execute(sql)
        conn.commit()
    for filename, query in queries(args.source,args.schema).items():
        export_query(conn,query,args.output_dir/filename)
        print('Exported',filename,flush=True)
    metadata = {
        'source':args.source,'schema':args.schema,
        'sql_sha256':hashlib.sha256(sql_path.read_bytes()).hexdigest(),
        'exports': {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in args.output_dir.glob('*.csv') if p.name.startswith('mimiciv' if args.source=='mimic' else 'eicu')}
    }
    (args.output_dir/f'{args.source}_extraction_manifest.json').write_text(json.dumps(metadata,indent=2),encoding='utf-8')
    conn.close()


if __name__ == '__main__':
    main()
