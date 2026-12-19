"""Samples without reads (release 0.4.1): the two guards in qcCollect.py.

0.4.0 crashed on an empty library: cutadapt writes null for the bases before the adapter, and the counting step
writes an empty median read length. Each guard must take only that input; anything else is read as before. The
guards in parseMappings.py (inline in its counting) are covered by the zero-read run of the release validation
(an empty sample, one aligning nowhere and one of adapter dimers only, in one run with four normal samples).
"""
import json

import pytest

import qcCollect
from conftest import DICTIONARY, FIXTURES


def trim_log(tmp_path, reads_in, bases):
    """The level A single-end trimming log of S1, as sample Z0 with the given input count and adjacent bases."""
    report = json.loads((FIXTURES / 'levelA_se' / 'trimmed' / 'logs' / 'S1.trim.cutadapt.json').read_text())
    counts = report['read_counts']
    counts.update(input=reads_in, output=0 if reads_in == 0 else counts['output'],
                  read1_with_adapter=0 if reads_in == 0 else counts['read1_with_adapter'])
    if reads_in == 0:
        counts['filtered']['too_short'] = 0
    report['adapters_read1'][0]['three_prime_end']['adjacent_bases'] = bases
    logs = tmp_path / 'trimmed' / 'logs'
    logs.mkdir(parents=True)
    (logs / 'Z0.trim.cutadapt.json').write_text(json.dumps(report))
    return tmp_path


def test_a_trimming_log_without_reads_gives_zero_counts(tmp_path):
    out = trim_log(tmp_path, 0, None)
    c = qcCollect.Collector(DICTIONARY, 'se', ['Z0'])
    qcCollect.read_cutadapt_trim(c, out, 'Z0')
    assert c.get('Z0', 'trim.reads_in') == 0 and c.get('Z0', 'trim.reads_written') == 0


def test_null_bases_with_reads_still_fail(tmp_path):
    """The guard is for the empty sample only: null bases in a log with reads are not hidden."""
    out = trim_log(tmp_path, 1082, None)
    with pytest.raises(TypeError):
        qcCollect.read_cutadapt_trim(qcCollect.Collector(DICTIONARY, 'se', ['Z0']), out, 'Z0')


def metrics_log(tmp_path, median):
    """The level A paired-end metrics log of S1, as sample Z0 with the given median read length."""
    lines = (FIXTURES / 'levelA_pe' / 'metrics' / 'S1.log').read_text().splitlines()
    lines = [line.replace('S1', 'Z0', 1) if line.startswith('sample,') else line for line in lines]
    lines = [f'median_read_length,{median}' if line.startswith('median_read_length,') else line for line in lines]
    (tmp_path / 'metrics').mkdir()
    (tmp_path / 'metrics' / 'Z0.log').write_text('\n'.join(lines) + '\n')
    return tmp_path


def test_an_empty_median_read_length_gives_no_median(tmp_path):
    out = metrics_log(tmp_path, '')
    c = qcCollect.Collector(DICTIONARY, 'pe', ['Z0'])
    qcCollect.read_sample_metrics_log(c, out, 'Z0')
    assert c.get('Z0', 'assign.median_read_length') is None and 'mapping_total' in c.facts['Z0']


def test_a_median_read_length_is_read_as_before(tmp_path):
    out = metrics_log(tmp_path, '23.5')
    c = qcCollect.Collector(DICTIONARY, 'pe', ['Z0'])
    qcCollect.read_sample_metrics_log(c, out, 'Z0')
    assert c.get('Z0', 'assign.median_read_length') == 23.5


def test_the_fixture_logs_have_the_lines_these_tests_replace():
    log = (FIXTURES / 'levelA_pe' / 'metrics' / 'S1.log').read_text()
    assert 'median_read_length,' in log and 'mapping_total,' in log and 'reads_total,' in log
