"""The section Groups of the QC report (release 0.4.1): on a run of twelve samples made from the level A fixture (its
four samples, three copies each) with a sample sheet whose columns can or cannot group the samples."""
import base64
import csv
import html as html_module
import json
import re
import shutil
import subprocess
import sys

import pytest
import yaml

from conftest import REPO, prepare_run, run_collector

sys.path.insert(0, str(REPO / 'docker' / 'scripts'))
import qcReport  # noqa: E402

REPORTER = REPO / 'docker' / 'scripts' / 'qcReport.py'
COPIES = [f'{s}_{k}' for s in ('S1', 'S2', 'S3', 'S4') for k in 'abc']        # S1_a, S1_b, S1_c, S2_a, ...
SHEET = {   # column: value per sample of COPIES
    'arm': ['A'] * 6 + ['B'] * 6,                                  # 6 + 6: groups
    'plate': ['P1'] * 5 + ['P2'] * 5 + ['P3'] * 2,                 # P3 (2 samples) is left out
    'site': [f'L{i}' for i in range(1, 10)] + ['L9'] * 3,           # 9 values: cannot group
    'note': ['x'] * 6 + [''] * 6,                                   # (empty) is a value of its own
}


def hazen(values, q):
    """Independent of numpy: the Hazen quantile (Hyndman and Fan type 5), position n*q + 0.5 (1-based)."""
    v = sorted(values)
    h = len(v) * q + 0.5
    lower = min(max(int(h), 1), len(v))
    upper = min(lower + 1, len(v))
    return v[lower - 1] + (h - int(h)) * (v[upper - 1] - v[lower - 1]) if h >= 1 else v[0]


@pytest.fixture(scope='module')
def twelve(tmp_path_factory):
    """The level A pe run, collected, then widened to twelve samples, and the report made on it."""
    tmp = tmp_path_factory.mktemp('groups')
    run, config_file = prepare_run(tmp, 'pe')
    report = run_collector(run, config_file)
    source = {s: s.split('_')[0] for s in COPIES}
    report['samples'] = {s: report['samples'][source[s]] for s in COPIES}
    report['provenance']['prov.samples'] = [[s, 'RiboMarker'] for s in COPIES]
    report['provenance']['prov.sample_sheet'] = {
        'file': 'sample_sheet.csv', 'columns': ['sample', 'fastq_file'] + list(SHEET), 'report_group': None,
        'rows': [[s, f'{s}_R1.fastq.gz'] + [SHEET[c][i] for c in SHEET] for i, s in enumerate(COPIES)]}
    (run / 'qc' / 'qc_metrics.json').write_text(json.dumps(report))
    with open(run / 'qc' / 'metrics_long.tsv', newline='') as f:
        rows = list(csv.reader(f, delimiter='\t'))
    with open(run / 'qc' / 'metrics_long.tsv', 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(rows[0])
        writer.writerows([r[:1] + [s] + r[2:] for s in COPIES for r in rows[1:] if r[1] == source[s]])
    shutil.rmtree(run / 'trimmed' / 'logs', ignore_errors=True)       # the tool reports are of the four originals
    result = subprocess.run([sys.executable, str(REPORTER), '--output', str(run)], cwd=REPO,
                            capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    sections = {p.name[:-len('_mqc.yaml')]: yaml.safe_load(p.read_text()) for p in (run / 'qc' / 'mqc').glob('*_mqc.yaml')}
    long = {}
    for r in rows[1:]:
        long.setdefault(r[1], {})[r[3]] = float(r[4])
    return run, sections, long


def tsv(run):
    with open(run / 'qc' / 'group_summary.tsv', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def test_which_columns_group(twelve):
    run, sections, _ = twelve
    text = sections['ribomarker_groups']['data']
    assert 'data-column="arm"' in text and 'data-column="plate"' in text and 'data-column="note"' in text
    assert 'data-column="site"' not in text and '<b>site</b>: 9 values: groups need 2 to 8' in text
    assert 'P3: left out, fewer than 3 samples (2)' in text and 'A: only 6 samples' in text
    notes = {r['note'] for r in tsv(run) if r['column'] == 'site'}
    assert notes == {'not eligible: 9 values: groups need 2 to 8'}
    assert {r['group'] for r in tsv(run) if r['column'] == 'note' and r['group']} == {'x', '(empty)'}


def test_the_numbers_equal_an_independent_computation(twelve):
    """kept reads and the miRNA fraction (rounded as the cohort summary) by group, with the Hazen formula above."""
    run, _, long = twelve
    members = {'A': COPIES[:6], 'B': COPIES[6:]}
    rows = {(r['group'], r['value']): r for r in tsv(run) if r['column'] == 'arm'}
    for group, samples in members.items():
        original = [long[s.split('_')[0]] for s in samples]           # each copy has its original's metrics
        kept = [m['assign.kept'] for m in original]
        mirna = [round(m.get('assign.class.miRNA.reads', 0.0) / m['assign.kept'], 4) for m in original]
        for name, values in (('kept', kept), ('miRNA', mirna)):
            row = rows[(group, name)]
            assert int(row['n']) == 6
            for column, q in (('q1', 0.25), ('median', 0.5), ('q3', 0.75)):
                assert float(row[column]) == pytest.approx(hazen(values, q), abs=1e-12), (group, name, column)


def hover(section):
    """The numbers report.js shows on hover (div.rm-hover in the section's description)."""
    encoded = re.search(r'class="rm-hover"[^>]*data-config="([^"]+)"', section['description']).group(1)
    return json.loads(base64.b64decode(encoded))


# The main numbers of Groups as box plots in three panels (read fate, RNA classes, library): box plots, points, a
# dataset per column and row, the column switch, per panel.
PANELS = {'ribomarker_groups_read_fate': ['reads_in', 'adapter_dimers', 'short_inserts', 'reads_into_mapping', 'mapped',
                                          'removed_by_policy', 'kept', 'spike_ins'],
          'ribomarker_groups_classes': ['miRNA', 'tRNA', 'Mt_tRNA', 'rRNA', 'Mt_rRNA', 'piRNA', 'snoRNA', 'snRNA',
                                        'lncRNA', 'protein_coding', 'genome_unannotated', 'other_classes'],
          'ribomarker_groups_library': ['median_read_length', 'library_size', 'library_size_non_rrna', 'mirna_detected',
                                        'mir451a_mir23a']}


def panel_rows(run, panel):
    """The rows of the panel that the run has (those in the TSV), in the panel's order."""
    present = {r['value'] for r in tsv(run) if r['value']}
    return [r for r in PANELS[panel] if r in present]


def test_three_box_panels_with_a_dataset_per_column_and_row_and_the_samples_as_points(twelve):
    run, sections, _ = twelve
    for panel in PANELS:
        box, rows = sections[panel], panel_rows(run, panel)
        assert rows, panel
        assert box['plot_type'] == 'box' and box['pconfig']['boxpoints'] == 'all' and box['pconfig']['sort_samples'] is False
        assert len(box['data']) == 3 * len(rows)                      # arm, plate, note x the panel's rows
        assert set(box['data'][0]) == {'arm: A', 'arm: B'} and set(box['data'][len(rows)]) == {'plate: P1', 'plate: P2'}
        assert [d['name'] for d in box['pconfig']['data_labels'][:len(rows)]] == \
            [qcReport.GROUP_BUTTONS.get(r, r) for r in rows]
        assert 'rm-by-column' in box['description'] and '["arm", "plate", "note"]' in box['description'].replace('&quot;', '"')


def test_the_box_values_are_the_samples_values_and_the_hover_numbers_the_tsvs(twelve):
    run, sections, _ = twelve
    summary = {(r['column'], r['group'], r['value']): r for r in tsv(run) if r['value']}
    for panel in PANELS:
        rows, numbers = panel_rows(run, panel), hover(sections[panel])
        for d, (column, row) in enumerate((c, r) for c in ('arm', 'plate', 'note') for r in rows):
            unit = qcReport.GROUP_ROWS[row][1]
            scale = 100 if unit == 'fraction' else 1
            assert numbers['units'][d] == ('%' if unit == 'fraction' else unit)
            for box, values in sections[panel]['data'][d].items():
                group = box.split(': ', 1)[1]
                r = summary[(column, group, row)]
                n, median, q1, q3, low, high = numbers['numbers'][d][box]
                assert n == int(r['n']) == len(values)
                for got, name in ((median, 'median'), (q1, 'q1'), (q3, 'q3'), (low, 'min'), (high, 'max')):
                    assert got == pytest.approx(scale * float(r[name]), abs=1e-9), (panel, column, group, row, name)
                assert min(values) == pytest.approx(low) and max(values) == pytest.approx(high)


def test_read_length_per_group_median_and_dashed_quartiles(twelve):
    _, sections, _ = twelve
    lengths = sections['ribomarker_groups_lengths']
    first = lengths['data'][0]
    assert {'arm: A median', 'arm: A Q1', 'arm: A Q3'} <= set(first)
    assert lengths['pconfig']['dash_styles']['arm: A Q1'] == 'dash' and 'arm: A median' not in lengths['pconfig']['dash_styles']
    assert lengths['pconfig']['colors']['arm: A median'] == lengths['pconfig']['colors']['arm: A Q3']
    # the hover numbers (median, Q1, Q3 per length) equal the plotted series; the dashes stay in the data
    # (report.js turns them into a band; without report.js's wrapper the dashed lines remain)
    numbers = hover(lengths)['numbers'][0]['arm: A']
    for x, (median, q1, q3) in zip(numbers['x'], numbers['q']):
        assert median == pytest.approx(first['arm: A median'][x], abs=1e-4)
        assert (q1, q3) == (pytest.approx(first['arm: A Q1'][x], abs=1e-4), pytest.approx(first['arm: A Q3'][x], abs=1e-4))


def test_composition_per_group_adds_up_to_100(twelve):
    _, sections, _ = twelve
    for dataset in sections['ribomarker_groups_composition']['data']:
        for group, row in dataset.items():
            assert sum(row.values()) == pytest.approx(100), group


def test_the_fold_out_names_the_run_folder_and_no_path(twelve):
    run, sections, _ = twelve
    for name in ('ribomarker_groups', 'ribomarker_samples'):
        text = sections[name]['data'] if name == 'ribomarker_groups' else sections[name]['description']
        assert 'Add metadata after the run' in text and f'/path/to/{run.name}' in text
    html = (run / 'qc' / 'report_technical.html').read_text()
    assert str(run.parent) not in html and not re.search(r'/(home|mnt|Users|sessions)/', html)


def test_the_sections_follow_general_statistics(twelve):
    run, _, _ = twelve
    html = (run / 'qc' / 'report_technical.html').read_text()
    # the three panels
    order = [html.find(f'id="{s}"') for s in ('ribomarker_general_stats', 'ribomarker_groups', 'ribomarker_groups_read_fate',
                                              'ribomarker_groups_classes', 'ribomarker_groups_library',
                                              'ribomarker_groups_lengths', 'ribomarker_read_fate')]
    assert -1 not in order and order == sorted(order)


ALWAYS_SHOWN = {'ribomarker_samples', 'ribomarker_guide', 'ribomarker_general_stats', 'ribomarker_tables',
                'ribomarker_provenance'}


def test_every_section_is_in_a_view_or_always_shown(twelve):
    """The views: each RiboMarker section is in exactly one of them or always shown, so that a new section
    has to be placed; the views travel in the guide, above the sections."""
    run, sections, _ = twelve
    guide = sections['ribomarker_guide']['data']
    views = json.loads(html_module.unescape(re.search(r'id="rm-views-config"[^>]*data-views="([^"]+)"', guide).group(1)))
    assert guide.index('rm-views-config') < guide.index('<script>')
    in_views = [i.replace('mqc-section-wrapper-', '') for ids in views.values() for i in ids]
    assert len(in_views) == len(set(in_views))
    assert set(sections) - {'ribomarker_mqc_versions'} <= set(in_views) | ALWAYS_SHOWN
    assert not set(in_views) & ALWAYS_SHOWN
    assert {i.replace('mqc-section-wrapper-', '') for i in views['groups']} == \
        {s for s in in_views if s.startswith('ribomarker_groups')}
    assert {'mqc-module-section-fastp', 'mqc-module-section-cutadapt'} <= set(views['samples'])


def test_the_first_choice_is_the_first_column_that_can_group(twelve):
    """Without report_group the report opens at the first column that can group (arm; in 0.4.0, (none));
    report_group still decides when set (test_report.py)."""
    _, sections, _ = twelve
    description = sections['ribomarker_samples']['description']
    config = json.loads(base64.b64decode(re.search(r'class="rm-colour-by" data-config="([^"]+)"', description).group(1)))
    assert config['first'] == 'arm'

