"""qcGroups.py -- groups of samples by a sample-sheet column, and their statistics, for the QC report's section Groups
(release 0.4.1; user guide, "The QC report").

A column can group the samples when it has 2 to 8 distinct values (an empty cell is the value "(empty)"), and still 2
groups after leaving out the groups of fewer than 3 samples. Statistics: n, the median and the quartiles by the Hazen
method (Hyndman and Fan type 5), the one Plotly uses for the report's box plots, so that the boxes and the tables show
the same numbers. Descriptive only: no tests.
"""
import csv
import os

import numpy

EMPTY = '(empty)'                 # the label of an empty cell, as in "Colour samples by"
MAX_VALUES = 8                    # the colours of qcReport.SAMPLE_GROUP_COLOURS
MIN_SAMPLES = 3                   # smaller groups are left out, and a table cell needs this many values
NOTE_BELOW = 10                   # smaller groups get the note "only N samples"
FASTQ_COLUMNS = ('sample', 'fastq_file', 'fastq_file2')

# The rows of the table, in order: (name in sampleValues.MEASURED, label, unit). Fractions are shown as %.
ROWS = (
    ('reads_in', 'reads in', 'reads'),
    ('adapter_dimers', 'adapter dimers (% of reads in)', 'fraction'),
    ('short_inserts', 'inserts of 1-14 nt (% of reads in)', 'fraction'),
    ('reads_into_mapping', 'reads into mapping', 'reads'),
    ('mapped', 'mapped (% of reads into mapping)', 'fraction'),
    ('removed_by_policy', 'removed as multimappers or antisense (% of mapped)', 'fraction'),
    ('kept', 'kept reads', 'reads'),
) + tuple((c, f'{c} (% of kept)', 'fraction') for c in ('miRNA', 'tRNA', 'Mt_tRNA', 'rRNA', 'Mt_rRNA', 'piRNA',
                                                         'snoRNA', 'snRNA', 'lncRNA', 'protein_coding',
                                                         'genome_unannotated')) + (
    ('other_classes', 'other classes (% of kept)', 'fraction'),
    ('spike_ins', 'spike-ins (% of reads into mapping)', 'fraction'),
    ('median_read_length', 'median read length, kept and unmapped reads', 'nt'),
    ('library_size', 'library size (reads in the gene table)', 'reads'),
    ('library_size_non_rrna', 'library size without rRNA', 'reads'),
    ('mirna_detected', 'miRNAs with more than 10 reads', 'features'),
    ('mir451a_mir23a', 'miR-451a / miR-23a-3p', 'ratio'),
)


def quartiles(values):
    """(q1, median, q3) of a list of numbers, Hazen method."""
    q1, median, q3 = numpy.percentile(numpy.asarray(values, dtype=float), [25, 50, 75], method='hazen')
    return float(q1), float(median), float(q3)


def sheet_columns(sheet, samples):
    """{column: [value per sample]} of the sheet's columns other than the sample and FASTQ ones, in the run's sample
    order; empty cells and samples missing from the sheet are EMPTY. sheet: prov.sample_sheet (columns, rows)."""
    columns = sheet.get('columns', [])
    if 'sample' not in columns:
        return {}
    by_sample = {row[columns.index('sample')]: row for row in sheet.get('rows', [])}
    return {c: [(by_sample.get(s, [''] * len(columns))[i] or EMPTY) for s in samples]
            for i, c in enumerate(columns) if c not in FASTQ_COLUMNS}


class Grouping:
    """The groups one column makes: groups {value: [samples]} in the order of first appearance (the order of the
    colours), the notes, and, if the column cannot group, the reason."""

    def __init__(self, column, values, samples):
        self.column, self.groups, self.notes, self.reason = column, {}, [], ''
        found = {}
        for sample, value in zip(samples, values):
            found.setdefault(value, []).append(sample)
        alike = {}
        for value in found:
            alike.setdefault(value.lower().replace(' ', ''), []).append(value)
        for names in alike.values():
            if len(names) > 1:
                self.notes.append('values that differ only in case or spaces, counted as different: '
                                  + ', '.join(repr(n) for n in names))
        if len(found) < 2:
            self.reason = '1 value'
            return
        if len(found) > MAX_VALUES:
            self.reason = f'{len(found)} values: groups need 2 to {MAX_VALUES}'
            return
        for value, members in found.items():
            if len(members) < MIN_SAMPLES:
                self.notes.append(f'{value}: left out, fewer than {MIN_SAMPLES} samples ({len(members)})')
            else:
                self.groups[value] = members
                if len(members) < NOTE_BELOW:
                    self.notes.append(f'{value}: only {len(members)} samples')
        if len(self.groups) < 2:
            self.reason = (f'after leaving out groups of fewer than {MIN_SAMPLES} samples, '
                           f'{len(self.groups)} group{"" if len(self.groups) == 1 else "s"} left')
            self.groups = {}

    @property
    def eligible(self):
        return not self.reason


def groupings(sheet, samples):
    """[Grouping] for every candidate column of the sheet, in the sheet's column order."""
    return [Grouping(c, v, samples) for c, v in sheet_columns(sheet, samples).items()]


def cell(values):
    """The statistics of one group and one value: {'n', 'q1', 'median', 'q3', 'min', 'max'}; the numbers None for
    fewer than MIN_SAMPLES values. values: the group's samples' values, None for a sample without one (left out)."""
    present = [v for v in values if v is not None]
    if len(present) < MIN_SAMPLES:
        return {'n': len(present), 'q1': None, 'median': None, 'q3': None, 'min': None, 'max': None}
    q1, median, q3 = quartiles(present)
    return {'n': len(present), 'q1': q1, 'median': median, 'q3': q3,
            'min': float(min(present)), 'max': float(max(present))}


def table(grouping, per_sample):
    """[(name, label, unit, {group: cell})] for an eligible grouping; per_sample: {sample: sampleValues.values(...)}.
    A row that no sample has (e.g. spike-ins with count_ribospike false) is left out."""
    rows = []
    for name, label, unit in ROWS:
        if all(per_sample[s].get(name) is None for s in per_sample):
            continue
        rows.append((name, label, unit, {g: cell([per_sample[s].get(name) for s in members])
                                         for g, members in grouping.groups.items()}))
    return rows


def number_text(value):
    return '' if value is None else repr(value)


def write_tsv(path, results):
    """qc/group_summary.tsv. results: [(grouping, table rows or None)]. Written under a temporary name and renamed."""
    tmp = f'{path}.tmp'
    with open(tmp, 'w', newline='') as f:
        writer = csv.writer(f, delimiter='\t', lineterminator='\n')
        writer.writerow(['column', 'group', 'n', 'value', 'unit', 'median', 'q1', 'q3', 'min', 'max', 'note'])
        for grouping, rows in results:
            if not grouping.eligible:
                writer.writerow([grouping.column] + [''] * 9 + [f'not eligible: {grouping.reason}'])
                continue
            for note in grouping.notes:
                writer.writerow([grouping.column] + [''] * 9 + [note])
            for name, _, unit, cells in rows:
                for group, c in cells.items():
                    note = f'fewer than {MIN_SAMPLES} values' if c['median'] is None else ''
                    writer.writerow([grouping.column, group, c['n'], name, unit, number_text(c['median']),
                                     number_text(c['q1']), number_text(c['q3']), number_text(c['min']),
                                     number_text(c['max']), note])
    os.replace(tmp, path)
