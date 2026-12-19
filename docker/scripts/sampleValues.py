"""sampleValues.py -- the per-sample values of the cohort summary and of the QC report's section Groups (release 0.4.1).

One definition for both, so that a group's median in the report is a median of the numbers the cohort summary shows
(the user guide, "Cohorts in batches", gives the columns). The values come from qc/metrics_long.tsv, which run folders
and cohort folders both have. Fractions and the miR-451a / miR-23a-3p ratio are rounded to 4 decimals, as the summary
writes them; counts are as read. A value that cannot be computed is None (an empty cell of the summary).
"""
import csv

SUMMARY_CLASSES = ('miRNA', 'tRNA', 'Mt_tRNA', 'rRNA', 'Mt_rRNA', 'piRNA', 'snoRNA', 'snRNA', 'lncRNA',
                   'protein_coding', 'genome_unannotated')
MEASURED = (('reads_in', 'adapter_dimers', 'short_inserts', 'reads_into_mapping', 'mapped', 'removed_by_policy', 'kept')
            + SUMMARY_CLASSES + ('other_classes', 'spike_ins', 'median_read_length', 'library_size',
                                 'library_size_non_rrna', 'mirna_detected', 'mir451a_mir23a'))
ROUNDED = (('adapter_dimers', 'short_inserts', 'mapped', 'removed_by_policy') + SUMMARY_CLASSES
           + ('other_classes', 'spike_ins', 'mir451a_mir23a'))          # written with 4 decimals


def read_metrics(path):
    """{sample: {metric_id: value}} of a qc/metrics_long.tsv; values as floats ('' and nan count as 0, as merge
    reads them)."""
    metrics = {}
    with open(path, newline='') as f:
        for record in csv.DictReader(f, delimiter='\t'):
            value = record['value']
            metrics.setdefault(record['sample'], {})[record['metric_id']] = (
                0.0 if value in ('', 'nan', 'NaN') else float(value))
    return metrics


def values(m, pe, spikes, genes, is_spike_class):
    """{name of MEASURED: float or None} for one sample's metrics m. pe: paired-end; spikes: count_ribospike; genes:
    the gene table was made (both removal settings on); is_spike_class(class): the class is a spike-in class."""
    def fraction(top, bottom):
        return round(top / bottom, 4) if top is not None and bottom else None

    unit = 'pairs' if pe else 'reads'
    reads_in = m.get('trim.pairs_in' if pe else 'trim.reads_in')
    kept = m.get('assign.kept')
    class_reads = {k[len('assign.class.'):-len('.reads')]: v for k, v in m.items()
                   if k.startswith('assign.class.') and k.endswith('.reads')}
    spike_classes = [k for k in class_reads if is_spike_class(k)]
    listed = sum(class_reads.get(k, 0.0) for k in SUMMARY_CLASSES if k not in spike_classes)
    other = kept - listed - sum(class_reads[k] for k in spike_classes) if kept is not None else None
    ratio = m.get('counts.rbc_mirna_ratio')
    result = {
        'reads_in': reads_in,
        'adapter_dimers': fraction(m.get(f'trim.adapter_dimer_{unit}'), reads_in),
        'short_inserts': fraction(m.get(f'trim.short_insert_{unit}'), reads_in),
        'reads_into_mapping': m.get('map.total_in'),
        'mapped': fraction(m.get('assign.mapped'), m.get('map.total_in')),
        'removed_by_policy': fraction(m.get('assign.removed_by_policy'), m.get('assign.mapped')),
        'kept': kept,
        'other_classes': fraction(other, kept),
        'spike_ins': fraction(m.get('spike.reads'), m.get('map.total_in')) if spikes else None,
        'median_read_length': m.get('assign.median_read_length'),
        'library_size': m.get('counts.library_size'),
        'library_size_non_rrna': m.get('counts.library_size_non_rrna'),
        'mirna_detected': m.get('counts.detected.miRNA.gt10', 0.0) if genes else None,
        'mir451a_mir23a': round(ratio, 4) if genes and ratio is not None else None,
    }
    for k in SUMMARY_CLASSES:
        result[k] = fraction(class_reads.get(k, 0.0), kept)
    return result
