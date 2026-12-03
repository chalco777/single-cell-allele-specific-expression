"""Audit saved gene-level Cuomo calls and their original Skyriver JSON rows.

This descriptive analysis fits no models and never labels disagreement as false
discovery. BH always retains the original 2,707-gene denominator.
"""
from pathlib import Path
import argparse
import hashlib
import json
import shlex
import subprocess

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'benchmarks/results/cuomo_overlap_audit_20261116'
SOURCE = ROOT / 'figures/cuomo_20261105/source_tables/pseudotime_full.parquet'
TARGETS = ['O', 'daesc_mix_linear', 'daesc_mix_spline']


def bh(values):
    p = np.asarray(values, dtype=float)
    order = np.argsort(p)
    result = np.empty(len(p))
    result[order] = np.minimum(1, np.minimum.accumulate(
        (p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1])
    return result


def save(name, value):
    value.to_csv(OUT / (name + '.csv'), index=False)


def verify_originals(data):
    requests = {}
    for row in data[data.method.isin(TARGETS)].itertuples():
        saved = json.loads(row.saved_row_json)
        requests.setdefault(row.source_path, []).append({
            'gene_id': row.gene_id, 'pvalue': saved.get('pvalue'),
            'status': saved.get('status'), 'source_hash': row.source_hash})
    remote = r'''
from pathlib import Path
import hashlib,json,math,sys
request=json.load(sys.stdin)
root=Path.home()/'sc2_project_20261030_full'
checked=0; mismatches=[]; files=[]
def same_number(a,b):
    if a is None or b is None:return a is None and b is None
    return a==b or (math.isnan(a) and math.isnan(b))
for relative, expected in request.items():
    path=root/relative
    if not path.exists():
        mismatches.append({'file':relative,'reason':'missing'});continue
    raw=path.read_bytes(); payload=json.loads(raw)
    rows={r['gene_id']:r for r in payload['rows']}
    files.append({'file':relative,'sha256':hashlib.sha256(raw).hexdigest(),
                  'bytes':len(raw),'rows':len(rows)})
    for e in expected:
        row=rows.get(e['gene_id']);checked+=1
        if row is None or not same_number(row.get('pvalue'),e['pvalue']) or row.get('status')!=e['status']:
            mismatches.append({'file':relative,'gene_id':e['gene_id'],'reason':'saved row differs'})
        if payload.get('provenance',{}).get('source')!=e['source_hash']:
            mismatches.append({'file':relative,'gene_id':e['gene_id'],'reason':'code provenance differs'})
print(json.dumps({'files_checked':len(files),'rows_checked':checked,
                  'mismatches':mismatches,'source_files':files}))
'''
    result = subprocess.run(
        ['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=15',
         '-o', 'ServerAliveInterval=10', '-o', 'ServerAliveCountMax=2',
         'skyriver', 'python3 -c ' + shlex.quote(remote)],
        input=json.dumps(requests), capture_output=True, text=True, timeout=120)
    if result.returncode:
        raise RuntimeError(result.stderr)
    audit = json.loads(result.stdout)
    (OUT / 'original_skyriver_verification.json').write_text(json.dumps(audit, indent=2) + '\n')
    assert not audit['mismatches'], audit['mismatches'][:5]
    assert audit['rows_checked'] == 3 * 2707 and audit['files_checked'] == 327
    return {k: v for k, v in audit.items() if k != 'source_files'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify-skyriver', action='store_true')
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)
    data = pd.read_parquet(SOURCE)
    methods = data.method.drop_duplicates().tolist()
    assert len(methods) == 19 and not data.duplicated(['method', 'gene_id']).any()
    assert data.groupby('method').size().eq(2707).all()
    embedded_rows_checked = 0
    for method, rows in data.groupby('method'):
        corrected = bh(np.where(rows.usable_p, rows.pvalue, 1.))
        assert np.allclose(corrected, rows.q_bh, rtol=1e-12, atol=1e-12)
        assert np.array_equal((corrected <= .05) & rows.usable_p, rows.candidate)
        for row in rows.itertuples():
            raw = json.loads(row.saved_row_json)
            assert raw['gene_id'] == row.gene_id
            if raw.get('pvalue') is not None:
                assert np.isclose(raw['pvalue'], row.pvalue, rtol=0, atol=0, equal_nan=True)
            else:
                assert pd.isna(row.pvalue)
            embedded_rows_checked += 1

    calls = data.pivot(index='gene_id', columns='method', values='candidate').reindex(columns=methods)
    usable = data.pivot(index='gene_id', columns='method', values='usable_p').reindex(columns=methods)
    qs = data.pivot(index='gene_id', columns='method', values='q_bh').reindex(columns=methods)
    support = calls.sum(axis=1)
    common = usable.all(axis=1)
    sets = {m: set(calls.index[calls[m]]) for m in methods}
    singleton = {m: set(calls.index[calls[m] & support.eq(1)]) for m in methods}
    reference_path = ROOT / 'benchmarks/results/cuomo_comparison_20261105/reference_labels_supp8.csv'
    reference = pd.read_csv(reference_path).set_index('gene_id').reindex(calls.index)
    names = pd.read_csv(ROOT / 'data/processed/cuomo/genes.tsv', sep='\t').set_index('gene_id').gene_name
    gene_table = pd.DataFrame({'gene_id': calls.index, 'gene_name': names.reindex(calls.index).values,
        'n_methods_calling': support.values, 'all_19_usable': common.values,
        'calling_methods': calls.apply(lambda r: ';'.join(r.index[r]), axis=1).values,
        'reference_tested': reference.positive.notna().values,
        'reference_positive': reference.positive.values})
    for method in methods:
        gene_table['candidate_' + method] = calls[method].values
        gene_table['q_' + method] = qs[method].values
    save('gene_level_calls', gene_table)
    records = []
    ref_records = []
    for method in methods:
        called = calls[method]
        records.append({'method': method, 'candidates': len(sets[method]),
            'exclusive_to_method': len(singleton[method]),
            'exclusive_fraction': len(singleton[method]) / len(sets[method]),
            'supported_by_another': len(sets[method]) - len(singleton[method]),
            'supported_by_at_least_two_others': int((called & support.ge(3)).sum()),
            'common_valid_candidates': int((called & common).sum()),
            'common_valid_exclusive': int((called & common & support.eq(1)).sum())})
        if method not in TARGETS:
            continue
        unique = gene_table.gene_id.isin(singleton[method])
        detail = gene_table.loc[unique].copy()
        detail['min_other_q'] = qs.loc[detail.gene_id].drop(columns=method).min(axis=1).values
        selected = data[data.method.eq(method)].set_index('gene_id').loc[detail.gene_id]
        for column in ['pvalue', 'q_bh', 'status', 'warnings', 'native_warning_or_nonconvergence', 'source_path']:
            detail[column] = selected[column].values
        save(method + '_exclusive_genes', detail)
        for label, genes in [('all', sets[method]), ('exclusive', singleton[method]),
                             ('supported', sets[method] - singleton[method])]:
            subset = reference.loc[sorted(genes)]
            tested = subset.positive.notna()
            ref_records.append({'method': method, 'set': label, 'genes': len(genes),
                'reference_tested': int(tested.sum()),
                'reference_positive': int(subset.loc[tested, 'positive'].astype(bool).sum()),
                'reference_non_significant': int((~subset.loc[tested, 'positive'].astype(bool)).sum()),
                'reference_unknown': int((~tested).sum())})
    summary = pd.DataFrame(records)
    save('method_exclusivity', summary)
    save('reference_coverage', pd.DataFrame(ref_records))
    pair_rows = []
    for method in TARGETS[1:]:
        a, b = sets[method], sets['O']
        pair_rows.append({'method': method, 'method_total': len(a), 'O_total': len(b),
            'shared': len(a & b), 'method_only_vs_O': len(a - b), 'O_only_vs_method': len(b - a),
            'jaccard': len(a & b) / len(a | b)})
    save('pairwise_vs_O', pd.DataFrame(pair_rows))
    family_rows = []
    for label, members in [('DAESC_Mix', TARGETS[1:]),
        ('all_DAESC', ['daesc_bb_linear', 'daesc_bb_spline'] + TARGETS[1:])]:
        family = calls[members].any(axis=1)
        other = calls.drop(columns=members).any(axis=1)
        family_rows.append({'group': label, 'candidates': int(family.sum()),
            'exclusive_to_group': int((family & ~other).sum()),
            'exclusive_fraction': float((family & ~other).sum() / family.sum())})
        save(label + '_family_exclusive_genes', gene_table[gene_table.gene_id.isin(calls.index[family & ~other])])
    save('family_exclusivity', pd.DataFrame(family_rows))
    external = ['airpart_day', 'daesc_bb_linear', 'daesc_bb_spline',
        'daesc_mix_linear', 'daesc_mix_spline', 'scdali_linear', 'scdali_rbf']
    O_external_support = int((calls['O'] & calls[external].any(axis=1)).sum())
    ranked = data[data.gene_id.isin(calls.index[common])]
    top_records = []
    for k in [100, 200, 300, 400]:
        top = {m: set(ranked[ranked.method.eq(m)].sort_values(['pvalue', 'gene_id']).head(k).gene_id)
               for m in methods}
        for m in methods:
            others = set.union(*(top[z] for z in methods if z != m))
            ordered = ranked[ranked.method.eq(m)].sort_values(['pvalue', 'gene_id'])
            cutoff = ordered.iloc[k-1].pvalue
            top_records.append({'k': k, 'method': m, 'exclusive': len(top[m] - others),
                'supported_by_another': len(top[m] & others), 'cutoff_p': cutoff,
                'cutoff_tie_size': int(ordered.pvalue.eq(cutoff).sum()),
                'universe': int(common.sum()), 'ties': 'p ascending, then gene ID'})
    save('matched_topk_sensitivity', pd.DataFrame(top_records))

    trade_path = ROOT / 'figures/calibracion_20261108/05_power_error_plotted.csv'
    trade = pd.read_csv(trade_path)
    fdr_path = ROOT / 'benchmarks/results/cuomo_null_audit_20261105/fdr_by_full_scenario.csv'
    fdr = pd.read_csv(fdr_path)
    mixed = fdr[~fdr.generator.isin(['variance_only', 'capture_confounded'])]
    assert mixed.groupby('method').size().eq(48).all()
    reconstructed = mixed.groupby('method').estimate.agg(['mean', 'max'])
    check = trade.set_index('method')
    assert np.allclose(reconstructed['mean'], check.loc[reconstructed.index, 'fdr'])
    assert np.allclose(reconstructed['max'], check.loc[reconstructed.index, 'worst_scenario_fdr'])
    # Independently recover recall from the 200 saved families in every mixed scenario.
    power_path = ROOT / 'benchmarks/results/v3_publication/power/family_power.parquet'
    power = pd.read_parquet(power_path, columns=['method', 'metric', 'effect_size', 'generator', 'family_power'])
    chosen = power[(power.metric.eq('family_bh')) & power.effect_size.eq('all') &
                   ~power.generator.isin(['variance_only', 'capture_confounded'])]
    assert chosen.groupby('method').size().eq(9600).all()
    recall = chosen.groupby('method').family_power.mean()
    assert np.allclose(recall, check.loc[recall.index, 'power'])
    joined = summary.merge(trade[['method', 'power', 'fdr', 'worst_scenario_fdr']], on='method')
    save('exclusivity_and_simulated_FDR', joined)
    save('simulated_fdr_by_depth', mixed.groupby(['method', 'coverage']).estimate.agg(['mean', 'max']).reset_index())
    original = verify_originals(data) if args.verify_skyriver else {'performed': False}
    inputs = [SOURCE, reference_path, trade_path, fdr_path, power_path]
    audit = {'universe': 2707, 'methods': 19, 'common_valid_genes': int(common.sum()),
        'BH_q': .05, 'BH_denominator': 2707, 'embedded_original_rows_checked': embedded_rows_checked,
        'original_skyriver': original, 'O_supported_by_existing_methods': O_external_support,
        'new_fits': 0, 'new_simulations': 0,
        'input_sha256': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs},
        'script_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'interpretation': 'Exclusivity and overlap are descriptive agreement, not real-data truth labels or real-data FDR.'}
    (OUT / 'audit.json').write_text(json.dumps(audit, indent=2) + '\n')
    report = '''# Comparación de exclusividad: O y DAESC-Mix

Análisis de los 2.707 genes compartidos por 19 métodos, con BH q ≤ 0,05 en el denominador original. No se ajustaron modelos. `gene_level_calls.csv` contiene las llamadas y los q-valores de cada gen; los tres CSV de exclusivos contienen nombres, p/q, estados nativos y rutas originales.

## Resultados

O: 402 candidatos, 5 exclusivos (1,24%); 397 aparecen en otro método y 362 en al menos un método existente. Mix lineal: 387, 18 exclusivos (4,65%). Mix spline: 445, 70 exclusivos (15,73%). A igual universo evaluable (2.634 genes), los exclusivos son 5, 18 y 68, respectivamente; se mantienen los q-valores originales.

O y Mix lineal comparten 291 genes: 96 son de Mix pero no O y 111 de O pero no Mix. O y Mix spline comparten 303: 142 solo Mix respecto de O y 99 solo O respecto de Mix. Exclusivo frente a O no significa exclusivo frente a todos.

Las dos variantes Mix juntas seleccionan 535 genes, 97 exclusivos frente a los otros 17 métodos (18,13%). Al excluir del grupo comparador las cuatro variantes DAESC, los 557 candidatos de la familia DAESC incluyen 114 exclusivos (20,47%).

No es un patrón exclusivo de DAESC: E tiene 61/447 exclusivos (13,65%) y airpart 91/169 (53,85%). airpart usa grupos por día y no la misma hipótesis continua. A top-k iguales sobre los 2.634 genes evaluables, para k=100/200/300/400, O tiene 0/0/0/3 exclusivos; Mix lineal 3/5/8/9; Mix spline 5/10/18/20. Los empates se resuelven por ID y se registran en matched_topk_sensitivity.csv.

## Interpretación

En los mismos 48 escenarios simulados de Recall vs FDR, Mix lineal tiene recall 58,17%, FDR medio 7,16%, máximo 14,72%; Mix spline 61,39%, 9,15%, máximo 24,22%; O 62,56%, 4,20%, máximo 12,14%. Solo las dos variantes Mix superan 5% en el promedio de esta figura. O también supera el nominal en algunos escenarios. Son familias de 13 rasgos y no una estimación de FDR genómico en Cuomo.

La mayor exclusividad de Mix es compatible con una posible inflación de descubrimientos, pero no la confirma: puede reflejar potencia, hipótesis y formas diferentes, y umbrales. O es un omnibus de cuatro componentes y los métodos nuevos comparten estructura estadística; la coincidencia no es replicación independiente. La evidencia de inflación de FDR procede de las simulaciones con verdad conocida.

Hay señales que justifican investigar los exclusivos, sin etiquetarlos como falsos: 15/18 exclusivos de Mix lineal tienen algún otro método con q ≤ 0,10. De los 70 exclusivos de Mix spline, 12 tienen q ≤ 0,01. Entre los exclusivos spline solo 25 están testados en la referencia Cuomo y 5 son positivos, frente a 110/177 de los spline compartidos. Las 45 ausencias de referencia son desconocidas y los no significativos no son negativos confirmados. Además, 28/70 exclusivos spline tienen algún estado nativo distinto de Converged Converged, frente a 5/18 de Mix lineal. Las advertencias numéricas frecuentes no son, por sí solas, evidencia de falsos positivos.

`audit.json` registra las verificaciones y hashes. `original_skyriver_verification.json` compara los p-valores y estados de los 8.121 ajustes originales con las filas usadas en el análisis, y conserva los hashes de sus 327 archivos JSON.
'''
    (OUT / 'REPORT_ES.md').write_text(report)
    print(joined[joined.method.isin(TARGETS)].to_string(index=False))
    print(json.dumps(audit, indent=2))


if __name__ == '__main__':
    main()
