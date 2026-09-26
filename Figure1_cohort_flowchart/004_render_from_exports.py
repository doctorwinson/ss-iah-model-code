"""Update cohort counts from private exports and call the bundled renderer.

No diagram geometry is implemented here. The global skill script is preferred;
the repository copy supports reproduction on other computers.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    here = Path(__file__).resolve().parent
    config = json.loads((here/'figure1_cohort_flowchart_config_plos_compact.json').read_text(encoding='utf-8-sig'))
    config['layout']['outcome_w'] = 1.42
    config['layout']['exclusion_w'] = 1.92
    for j, stem in enumerate(['mimiciv','eicu']):
        with (args.data_dir/f'{stem}_cohort_flow_counts.csv').open(encoding='utf-8-sig') as f:
            counts = {r['step']:int(r['n']) for r in csv.DictReader(f)}
        filename = 'mimiciv_analysis_dataset_primary.csv' if j==0 else 'eicu_analysis_dataset_external_validation.csv'
        with (args.data_dir/filename).open(encoding='utf-8-sig') as f:
            rows = list(csv.DictReader(f))
        cohort = config['cohorts'][j]
        keys = [
            'adult_first_icu_los_ge_24h' if j==0 else 'adult_first_icu_within_hospitalization_los_ge_24h',
            'suspected_infection_24h' if j==0 else 'suspected_infection_proxy_24h',
            'suspected_infection_and_sofa_ge_2' if j==0 else 'suspected_infection_and_sofa_proxy_ge_2',
            'plus_vasopressor_24h','plus_lactate_gt_2_24h','baseline_nonhypernatremia',
            'final_model_dataset' if j==0 else 'final_external_validation_dataset']
        values = [counts[k] for k in keys]
        if any(a<b for a,b in zip(values,values[1:])):
            raise ValueError('Non-monotone cohort counts')
        for box,n in zip(cohort['main_flow'],values):
            box['n'] = f'{n:,}'
        events = sum(int(r['iah_24_72h_flag']) for r in rows)
        cohort['main_flow'][-1]['label'] = f'Final analytic cohort; events = {events}'
        cohort['main_flow'][5]['label'] = 'Baseline Na eligible'
        for k,excl in enumerate(cohort['exclusions']):
            excl['n'] = f'{values[k]-values[k+1]:,}'
        cohort['exclusions'][4]['label'] = 'Excluded: baseline Na unavailable or >145'
        cohort['exclusions'][5]['label'] = 'Excluded: missing Na or uncertain period' if j==0 else 'Excluded: no follow-up Na before ICU discharge'
        if j==0:
            for group,(label,split) in zip(cohort['final_groups'],[
                ('Train','train'),('Select','internal_temporal_val'),('Later','out_of_time_val')]):
                part=[r for r in rows if r['time_split']==split]
                group['n']=f'{len(part):,}'
                group['label']=f'{label} events = {sum(int(r["iah_24_72h_flag"]) for r in part)}'
        # The global template supports six retained steps. Combine infection
        # and organ dysfunction in one eligibility step without changing counts.
        cohort['main_flow'].pop(1)
        cohort['exclusions'][0] = {
            'after_step':1,
            'label':'Excluded: no infection or SOFA <2',
            'n':f'{values[0]-values[2]:,}'
        }
        cohort['exclusions'].pop(1)
        for k, exclusion in enumerate(cohort['exclusions'],start=1):
            exclusion['after_step']=k
    args.output_dir.mkdir(parents=True,exist_ok=True)
    config_path=args.output_dir/'figure1_audited_config.json'
    config_path.write_text(json.dumps(config,indent=2),encoding='utf-8')
    global_script=Path.home()/'.codex/skills/scientific-cohort-flowchart/scripts/generate_scientific_cohort_flowchart.py'
    renderer=global_script if global_script.exists() else here/'generate_scientific_cohort_flowchart.py'
    print('Renderer:',renderer,flush=True)
    subprocess.run([sys.executable,str(renderer),'--config',str(config_path),'--output-dir',str(args.output_dir)],check=True)


if __name__=='__main__':
    main()
