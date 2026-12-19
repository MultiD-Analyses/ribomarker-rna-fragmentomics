"""qcGroups.py and sampleValues.py (release 0.4.1): which sheet columns group the samples, the small-group rule, the
statistics (Hazen quartiles, as Plotly's box plots), the TSV, and the per-sample values of the cohort summary."""
import csv
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'scripts'))
import qcGroups as g  # noqa: E402
import sampleValues  # noqa: E402


def grouping(values):
    samples = [f'S{i}' for i in range(1, len(values) + 1)]
    return g.Grouping('col', values, samples)


# ----------------------------------------------------------------------------- which columns group
def test_one_value_cannot_group():
    assert grouping(['a'] * 5).reason == '1 value'


def test_two_to_eight_values_group_and_nine_do_not():
    assert grouping(['a'] * 3 + ['b'] * 3).eligible
    assert grouping([v for v in 'abcdefgh' for _ in range(3)]).eligible
    assert grouping([v for v in 'abcdefghi' for _ in range(3)]).reason == '9 values: groups need 2 to 8'


def test_an_empty_cell_is_a_value_of_its_own():
    sheet = {'columns': ['sample', 'fastq_file', 'site'], 'rows': [[f'S{i}', 'x.fq.gz', '' if i > 3 else 'A']
                                                                   for i in range(1, 7)]}
    (only,) = g.groupings(sheet, [f'S{i}' for i in range(1, 7)])
    assert only.column == 'site' and list(only.groups) == ['A', g.EMPTY]


def test_groups_of_fewer_than_three_are_left_out_and_under_ten_noted():
    found = grouping(['a'] * 3 + ['b'] * 10 + ['c'] * 2)
    assert found.eligible and list(found.groups) == ['a', 'b']
    assert 'c: left out, fewer than 3 samples (2)' in found.notes and 'a: only 3 samples' in found.notes
    assert not any(n.startswith('b:') for n in found.notes)


def test_a_column_left_with_one_group_cannot_group():
    found = grouping(['a'] * 4 + ['b'])
    assert not found.eligible and found.reason == 'after leaving out groups of fewer than 3 samples, 1 group left'
    assert found.groups == {}


def test_values_that_differ_only_in_case_or_spaces_are_named():
    found = grouping(['Case'] * 3 + ['case'] * 3)
    assert found.eligible and any('differ only in case or spaces' in n for n in found.notes)


def test_groups_keep_the_order_of_first_appearance():
    assert list(grouping(['b', 'a', 'b', 'a', 'b', 'a']).groups) == ['b', 'a']


# ----------------------------------------------------------------------------- statistics
def test_hazen_quartiles_as_plotly():
    """Plotly's box quartiles (quartilemethod 'linear', r*n - 0.5): 1.5 and 3.5 for 1..4 (numpy's default: 1.75, 3.25)."""
    assert g.quartiles([1, 2, 3, 4]) == (1.5, 2.5, 3.5)
    assert g.quartiles([2, 3, 4, 5, 6]) == (2.75, 4.0, 5.25)


def test_a_cell_needs_three_values():
    # a cell also has min and max (the hover of the box plots); None, as the quartiles, below three values
    assert g.cell([1.0, None, 2.0]) == {'n': 2, 'q1': None, 'median': None, 'q3': None, 'min': None, 'max': None}
    assert g.cell([1.0, 2.0, 3.0, None])['median'] == 2.0 and g.cell([1.0, 2.0, 3.0, None])['n'] == 3
    assert (g.cell([3.0, 1.0, None, 2.0])['min'], g.cell([3.0, 1.0, None, 2.0])['max']) == (1.0, 3.0)


def test_the_table_and_the_tsv(tmp_path):
    found = grouping(['a'] * 3 + ['b'] * 3)
    per_sample = {f'S{i}': {'kept': float(i * 10), 'spike_ins': None} for i in range(1, 7)}
    rows = g.table(found, per_sample)
    assert [r[0] for r in rows] == ['kept']                                 # no sample has spike_ins
    assert rows[0][3]['a']['median'] == 20.0 and rows[0][3]['b']['median'] == 50.0
    path = tmp_path / 'group_summary.tsv'
    g.write_tsv(path, [(found, rows), (grouping(['x'] * 6), None)])
    lines = list(csv.reader(open(path), delimiter='\t'))
    # the columns min and max are the hover's numbers
    assert lines[0] == ['column', 'group', 'n', 'value', 'unit', 'median', 'q1', 'q3', 'min', 'max', 'note']
    assert ['col', 'a', '3', 'kept', 'reads', '20.0', '12.5', '27.5', '10.0', '30.0', ''] in lines   # Hazen: 10, 20, 30
    assert lines[-1][-1] == 'not eligible: 1 value' and not (tmp_path / 'group_summary.tsv.tmp').exists()


# ----------------------------------------------------------------------------- per-sample values
def test_sample_values_are_floats_rounded_as_the_summary_writes_them():
    m = {'trim.pairs_in': 1000.0, 'trim.adapter_dimer_pairs': 333.0, 'map.total_in': 600.0, 'assign.mapped': 500.0,
         'assign.kept': 400.0, 'assign.class.miRNA.reads': 100.0, 'assign.class.RiboSpike-T1.reads': 50.0,
         'counts.rbc_mirna_ratio': 2.123456, 'spike.reads': 60.0}
    v = sampleValues.values(m, True, True, True, lambda c: c.startswith('RiboSpike'))
    assert v['adapter_dimers'] == 0.333 and v['miRNA'] == 0.25 and v['tRNA'] == 0.0
    assert v['other_classes'] == round((400 - 100 - 50) / 400, 4) and v['mir451a_mir23a'] == 2.1235
    assert v['short_inserts'] is None and v['mirna_detected'] == 0.0 and v['library_size'] is None
    off = sampleValues.values(m, True, False, False, lambda c: False)
    assert off['spike_ins'] is None and off['mirna_detected'] is None and off['mir451a_mir23a'] is None


def test_a_sample_without_kept_reads_has_no_fractions():
    v = sampleValues.values({'trim.reads_in': 0.0, 'assign.kept': 0.0}, False, True, True, lambda c: False)
    assert v['reads_in'] == 0.0 and v['adapter_dimers'] is None and v['miRNA'] is None


@pytest.mark.parametrize('value', ['', 'nan'])
def test_read_metrics_counts_empty_and_nan_as_zero(tmp_path, value):
    path = tmp_path / 'metrics_long.tsv'
    path.write_text('run_id\tsample\tsection\tmetric_id\tvalue\tunit\tpipeline_version\n'
                    f'r\tS1\tassign\tassign.kept\t{value}\treads\t0.4.1\nr\tS1\tassign\tassign.mapped\t7\treads\t0.4.1\n')
    assert sampleValues.read_metrics(path) == {'S1': {'assign.kept': 0.0, 'assign.mapped': 7.0}}
