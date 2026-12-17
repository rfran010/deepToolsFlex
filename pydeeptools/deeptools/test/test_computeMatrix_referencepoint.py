import argparse
import gzip
import json
import math
import os.path
import tempfile
from typing import Any

import numpy as np
import pyBigWig
import pytest

import deeptools.computeMatrix2 as cm

ALLOWED_DELTA = 1.0
ADDITIONAL_SIGNAL_METADATA = {
    "absolute_values",
    "antisense_negated",
    "replicate_summary",
    "sample_group_indices",
    "sample_kinds",
    "sample_parent_indices",
    "strand_summary",
    "transform",
    "transform_pseudocount",
    "transform_scope",
}
ROOT = os.path.dirname(os.path.abspath(__file__)) + "/test_data/test_computematrix/"
REGIONS_IN1 = ROOT + "input_computeMatrix_regions1.bed"
REGIONS_IN2 = ROOT + "input_computeMatrix_regions2.bed"
REGIONS_GTF = ROOT + "input_computeMatrix_regions3.gtf"
REGIONS_IN1_GZ = ROOT + "input_computeMatrix_regions1.bed.gz"
REGIONS_GTF_GZ = ROOT + "input_computeMatrix_regions3.gtf.gz"
REGIONS_BED12 = ROOT + "input_computeMatrix_regions4bed12.bed"
BL = ROOT + "input_computeMatrix_blacklist.bed"
BIGWIG_IN1 = ROOT + "input_computeMatrix_bw1.bw"
BIGWIG_IN2 = ROOT + "input_computeMatrix_bw2.bw"
BIGWIG_IN3 = ROOT + "input_computeMatrix_bw3.bw"
BIGWIG_IN4 = ROOT + "input_computeMatrix_bw4.bw"

def _parse_mat_gz(file_path: str) -> tuple[dict[str, Any], list[list[float]]]:
    """
    Parse a .mat.gz file into header and numeric data.

    Args:
        file_path: Path to the .mat.gz file

    Returns:
        Tuple of (header_dict, data_matrix) where data_matrix is list of lists of floats
    """
    with gzip.open(file_path, 'rt') as f:
        lines = f.readlines()

    if not lines:
        raise ValueError("File is empty")

    # Parse header (first line)
    header_line = lines[0].strip()
    if not header_line.startswith('@'):
        raise ValueError(f"Header must start with '@', got: {header_line[:20]}...")

    header_dict = json.loads(header_line[1:])

    # Parse data lines (starting from second line)
    data_lines = lines[1:]
    data_matrix = []

    for i, line in enumerate(data_lines):
        line = line.strip()
        if not line:
            continue

        parts = line.split('\t')
        # Skip header row if present
        if parts[0] == "chromosome":
            continue

        # Extract numeric values (from column 6 onwards)
        try:
            values = [float(x) if x != 'nan' else float('nan') for x in parts[6:]]
            data_matrix.append(values)
        except ValueError as e:
            raise ValueError(f"Error parsing numeric values in line {i+1}: {e}")

    return header_dict, data_matrix

def _compare_mat_gz(observed_file: str, expected_file: str) -> tuple[list[str], list[str], dict[str, list[str]]]:
    """
    Compare two .mat.gz files for header and data equality.
    """

    # Parse both files
    obs_header, obs_data = _parse_mat_gz(observed_file)
    exp_header, exp_data = _parse_mat_gz(expected_file)

    header_differences = []

    # Get all keys from both headers
    all_keys = set(obs_header.keys()) | set(exp_header.keys())

    for key in all_keys:
        if key not in obs_header:
            header_differences.append(f"Missing key in observed: {key}")
        elif key not in exp_header:
            # scale-regions, no default has no 'startlabel' or 'endlabel' in json header
            if key in {'startLabel', 'endLabel'} | ADDITIONAL_SIGNAL_METADATA:
                continue
            header_differences.append(f"Missing key in expected: {key}")
        else:
            # Compare values
            obs_val = obs_header[key]
            exp_val = exp_header[key]

            # Special handling for NaN values
            if isinstance(obs_val, list) and isinstance(exp_val, list):
                # For lists, check if they're equal (handling NaN properly)
                if len(obs_val) != len(exp_val):
                    header_differences.append(f"List length mismatch for key '{key}': {len(obs_val)} vs {len(exp_val)}")
                else:
                    for i, (obs_item, exp_item) in enumerate(zip(obs_val, exp_val)):
                        if isinstance(obs_item, float) and isinstance(exp_item, float):
                            if np.isnan(obs_item) and np.isnan(exp_item):
                                continue  # Both NaN, equal
                            elif np.isnan(obs_item) or np.isnan(exp_item):
                                header_differences.append(f"NaN mismatch at index {i} in key '{key}': {obs_item} vs {exp_item}")
                            elif abs(obs_item - exp_item) > ALLOWED_DELTA:
                                header_differences.append(f"Float value mismatch at index {i} in key '{key}': {obs_item} vs {exp_item}")
                        elif obs_item != exp_item:
                            # Escape for group_labels, which get _r1, ... in python
                            if key == 'group_labels':
                                # if only 1 region, python implement defaults to 'genes'
                                if len(obs_val) == 1 and len(exp_val) == 1 and exp_val[0] == 'genes':
                                    continue
                                _obs_item = obs_item.split('/')[-1].split('.')[0]
                                _exp_item = exp_item.split('/')[-1].split('.')[0]
                                if _obs_item != _exp_item:
                                    header_differences.append(f"Value mismatch at index {i} in key '{key}': {_obs_item} vs {_exp_item}")
                            else:
                                header_differences.append(f"Value mismatch at index {i} in key '{key}': {obs_item} vs {exp_item}")
            else:
                # For non-list values, simple comparison
                if isinstance(obs_val, float) and isinstance(exp_val, float):
                    if np.isnan(obs_val) and np.isnan(exp_val):
                        continue  # Both NaN, equal
                    elif np.isnan(obs_val) or np.isnan(exp_val):
                        header_differences.append(f"NaN mismatch for key '{key}': {obs_val} vs {exp_val}")
                    elif abs(obs_val - exp_val) > ALLOWED_DELTA:
                        header_differences.append(f"Float value mismatch for key '{key}': {obs_val} vs {exp_val}")
                elif obs_val != exp_val:
                    header_differences.append(f"Value mismatch for key '{key}': {obs_val} vs {exp_val}")

    data_differences = []
    rowdiffdict = {}
    if len(obs_data) != len(exp_data):
        data_differences.append(f"Data rows mismatch: {len(obs_data)} vs {len(exp_data)}")
    else:
        # Check each row
        min_rows = min(len(obs_data), len(exp_data))
        for i in range(min_rows):
            obs_row = obs_data[i]
            exp_row = exp_data[i]

            if len(obs_row) != len(exp_row):
                data_differences.append(f"Row {i} column count mismatch: {len(obs_row)} vs {len(exp_row)}")
            else:
                # Check each value in the row
                for j in range(len(obs_row)):
                    obs_val = obs_row[j]
                    exp_val = exp_row[j]

                    if isinstance(obs_val, float) and isinstance(exp_val, float):
                        if np.isnan(obs_val) and np.isnan(exp_val):
                            continue  # Both NaN, equal
                        elif np.isnan(obs_val) or np.isnan(exp_val):
                            data_differences.append(f"NaN mismatch at row {i}, col {j}: {obs_val} vs {exp_val}")
                            if i not in rowdiffdict:
                                rowdiffdict[i] = [obs_row, exp_row]
                        elif abs(obs_val - exp_val) > ALLOWED_DELTA:
                            data_differences.append(f"Float value mismatch at row {i}, col {j}: {obs_val} vs {exp_val}")
                            if i not in rowdiffdict:
                                rowdiffdict[i] = [obs_row, exp_row]
                    elif obs_val != exp_val:
                        data_differences.append(f"Value mismatch at row {i}, col {j}: {obs_val} vs {exp_val}")
                        if i not in rowdiffdict:
                            rowdiffdict[i] = [obs_row, exp_row]

    return (header_differences, data_differences, rowdiffdict)

def _compare_tab_files(observed, expected, rtol=1e-3, atol=ALLOWED_DELTA):
    """Compare two tab files with floating-point tolerance."""
    with open(observed) as f: obs = [line.strip().split('\t') for line in f if line.strip() and not line.startswith('#')]
    with open(expected) as f: exp = [line.strip().split('\t') for line in f if line.strip() and not line.startswith('#')]

    if len(obs) != len(exp): return False, [f"Row count: {len(obs)} vs {len(exp)}"]

    diffs = []
    for i, (o, e) in enumerate(zip(obs, exp)):
        if len(o) != len(e):
            diffs.append(f"Row {i+1} col count: {len(o)} vs {len(e)}")
            continue
        for j, (a, b) in enumerate(zip(o, e)):
            try:
                fa, fb = float(a), float(b)

                if math.isnan(fa) or math.isnan(fb):
                    # Only equal if both are NaN
                    if not (math.isnan(fa) and math.isnan(fb)):
                        diffs.append(f"Row {i+1}, Col {j+1}: {a} vs {b}")
                elif not (fa == fb or (abs(fa-fb) <= atol + rtol*abs(fb))):
                    diffs.append(f"Row {i+1}, Col {j+1}: {a} vs {b}")
            except ValueError:
                # sames 'genes'/'regions' naming in python3 as before
                if ':' in a and ':' in b:
                    a = a.split(':')[1]
                    b = b.split(':')[1]
                # Deal with 'nan'
                if a != b:
                    diffs.append(f"Row {i+1}, Col {j+1}: '{a}' vs '{b}'")

    return len(diffs) == 0, diffs

def _compare_bed_files(observed, expected):
    """Compare BED files ignoring header lines and the last field."""
    with open(observed) as f:
        obs = [line.strip() for line in f if line.strip() and not line.startswith('#')]
    with open(expected) as f:
        exp = [line.strip() for line in f if line.strip() and not line.startswith('#')]
    diffs = []
    for i, (a, b) in enumerate(zip(obs, exp)):
        # Split lines and compare all fields except the last one
        a_fields = a.split('\t')
        b_fields = b.split('\t')

        if len(a_fields) != len(b_fields):
            diffs.append(f"Line {i+1}: field count mismatch {len(a_fields)} vs {len(b_fields)}")
        else:
            # Compare all fields except the last one
            if a_fields[:-1] != b_fields[:-1]:
                diffs.append(f"Line {i+1}: {a} vs {b} (ignoring last field)")
    if diffs:
        return False, diffs
    return True, []


def test_compute_matrix_refpoint():
    exp_npz = ROOT + "mat.gz"
    exp_mat = ROOT + "mat.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 20 -a 20
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_bed_gz():
    exp_npz = ROOT + "mat.gz"
    exp_mat = ROOT + "mat.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1_GZ}
    --scoreFileName {BIGWIG_IN1}
    -b 20 -a 20
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint2():
    exp_npz = ROOT + "mat2.gz"
    exp_mat = ROOT + "mat2.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3} {BIGWIG_IN4}
    -b 30 -a 30 --binSize 30
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_multibed():
    exp_npz = ROOT + "mat_multibed.gz"
    exp_mat = ROOT + "mat_multibed.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1}
    -b 20 -a 20
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_multibw():
    exp_npz = ROOT + "mat_multibw.gz"
    exp_mat = ROOT + "mat_multibw.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 20 -a 20
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_a270b310():
    exp_npz = ROOT + "mat_a270_b310.gz"
    exp_mat = ROOT + "mat_a270_b310.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 310 -a 270
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_bs30():
    exp_npz = ROOT + "mat_bs30.gz"
    exp_mat = ROOT + "mat_bs30.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 210 -a 210 --binSize 30
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_bed():
    exp_npz = ROOT + "mat_bs30.gz"
    exp_bed = ROOT + "mat_bs30.bed"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_bed = tempfile.mkstemp(suffix='.bed')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 210 -a 210 --binSize 30
    -o {outfile_npz} --outFileSortedRegions {outfile_bed}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    bed_match, bed_diffs = _compare_bed_files(outfile_bed, exp_bed)
    assert bed_match, f"bed mismatch: {bed_diffs}"

def test_compute_matrix_refpoint_TES():
    exp_npz = ROOT + "mat_tes.gz"
    exp_mat = ROOT + "mat_tes.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 210 -a 210 --binSize 30
    --referencePoint TES
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_center():
    exp_npz = ROOT + "mat_center.gz"
    exp_mat = ROOT + "mat_center.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 210 -a 210 --binSize 30
    --referencePoint center
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_nanafterend():
    exp_npz = ROOT + "mat_nan.gz"
    exp_mat = ROOT + "mat_nan.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 210 -a 210 --binSize 30
    --nanAfterEnd
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sort_no():
    exp_npz = ROOT + "mat_sort_no.gz"
    exp_mat = ROOT + "mat_sort_no.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 210 -a 210 --binSize 30
    --sortRegions no
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sort_ascend():
    exp_npz = ROOT + "mat_ascend.gz"
    exp_mat = ROOT + "mat_ascend.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 210 -a 210 --binSize 30
    --sortRegions ascend
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sort_descend():
    exp_npz = ROOT + "mat_descend.gz"
    exp_mat = ROOT + "mat_descend.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --scoreFileName {BIGWIG_IN1}
    -b 210 -a 210 --binSize 30
    --sortRegions descend
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sort_descend_median():
    exp_npz = ROOT + "mat_descend_median.gz"
    exp_mat = ROOT + "mat_descend_median.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --sortRegions descend
    --sortUsing median
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sort_descend_max():
    exp_npz = ROOT + "mat_descend_max.gz"
    exp_mat = ROOT + "mat_descend_max.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --sortRegions descend
    --sortUsing max
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sort_descend_min():
    exp_npz = ROOT + "mat_descend_min.gz"
    exp_mat = ROOT + "mat_descend_min.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --sortRegions descend
    --sortUsing min
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sort_descend_sum():
    exp_npz = ROOT + "mat_descend_sum.gz"
    exp_mat = ROOT + "mat_descend_sum.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --sortRegions descend
    --sortUsing sum
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sort_descend_regionlength():
    exp_npz = ROOT + "mat_descend_regionlength.gz"
    exp_mat = ROOT + "mat_descend_regionlength.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --sortRegions descend
    --sortUsing region_length
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sort_usingsamples():
    exp_npz = ROOT + "mat_sortusingsamples.gz"
    exp_mat = ROOT + "mat_sortusingsamples.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --sortRegions descend
    --sortUsing sum
    --sortUsingSamples 1 3
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_avgtypemedian():
    exp_npz = ROOT + "mat_avgtypemedian.gz"
    exp_mat = ROOT + "mat_avgtypemedian.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --averageTypeBins median
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_avgtypemin():
    exp_npz = ROOT + "mat_avgtypemin.gz"
    exp_mat = ROOT + "mat_avgtypemin.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --averageTypeBins min
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_avgtypemax():
    exp_npz = ROOT + "mat_avgtypemax.gz"
    exp_mat = ROOT + "mat_avgtypemax.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --averageTypeBins max
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_avgtypestd():
    exp_npz = ROOT + "mat_avgtypestd.gz"
    exp_mat = ROOT + "mat_avgtypestd.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --averageTypeBins std
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_avgtypesum():
    exp_npz = ROOT + "mat_avgtypesum.gz"
    exp_mat = ROOT + "mat_avgtypesum.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 210 -a 210 --binSize 30
    --averageTypeBins sum
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_missingdataaszero():
    exp_npz = ROOT + "mat_maz.gz"
    exp_mat = ROOT + "mat_maz.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3} {BIGWIG_IN4}
    -b 30 -a 30 --binSize 30
    --missingDataAsZero
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_skipzeros():
    exp_npz = ROOT + "mat_skipzeros.gz"
    exp_mat = ROOT + "mat_skipzeros.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3} {BIGWIG_IN4}
    -b 210 -a 210 --binSize 30
    --skipZeros
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_thresh():
    exp_npz = ROOT + "mat_thresh.gz"
    exp_mat = ROOT + "mat_thresh.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3} {BIGWIG_IN4}
    -b 210 -a 210 --binSize 30
    --minThreshold 10000 --maxThreshold 50000
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_bl():
    exp_npz = ROOT + "mat_bl.gz"
    exp_mat = ROOT + "mat_bl.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3} {BIGWIG_IN4}
    -b 30 -a 30 --binSize 30
    --blackListFileName {BL}
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_sampleslabel():
    exp_npz = ROOT + "mat_sampleslabel.gz"
    exp_mat = ROOT + "mat_sampleslabel.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3} {BIGWIG_IN4}
    -b 30 -a 30 --binSize 30
    --samplesLabel "a" "b" "c" "d"
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_scale():
    exp_npz = ROOT + "mat_scale.gz"
    exp_mat = ROOT + "mat_scale.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1} {REGIONS_IN2}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3} {BIGWIG_IN4}
    -b 30 -a 30 --binSize 30
    --scale 3
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_bed12():
    exp_npz = ROOT + "mat_bed12.gz"
    exp_mat = ROOT + "mat_bed12.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_BED12}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 30 -a 30 --binSize 30
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_gtf():
    exp_npz = ROOT + "mat_gtf.gz"
    exp_mat = ROOT + "mat_gtf.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_GTF}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 30 -a 30 --binSize 30
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_gtf_gz():
    exp_npz = ROOT + "mat_gtf.gz"
    exp_mat = ROOT + "mat_gtf.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_GTF_GZ}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 30 -a 30 --binSize 30
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_bed12mg():
    exp_npz = ROOT + "mat_bed12mg.gz"
    exp_mat = ROOT + "mat_bed12mg.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_BED12}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 30 -a 30 --binSize 30
    --metagene
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_gtfmg():
    exp_npz = ROOT + "mat_gtfmg.gz"
    exp_mat = ROOT + "mat_gtfmg.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_GTF}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 30 -a 30 --binSize 30
    --metagene
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_gtfmglarge():
    exp_npz = ROOT + "mat_gtfmglarge.gz"
    exp_mat = ROOT + "mat_gtfmglarge.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_GTF}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 2000 -a 2000 --binSize 10
    --metagene
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_gtflarge():
    exp_npz = ROOT + "mat_gtflarge.gz"
    exp_mat = ROOT + "mat_gtflarge.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_GTF}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 2000 -a 2000 --binSize 10
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"

def test_compute_matrix_refpoint_gtfmgid():
    exp_npz = ROOT + "mat_gtfmg_id.gz"
    exp_mat = ROOT + "mat_gtfmg_id.tab"

    _, outfile_npz = tempfile.mkstemp(suffix='.gz')
    _, outfile_mat = tempfile.mkstemp(suffix='.tab')
    args = f"""
    reference-point
    --regionsFileName {REGIONS_GTF}
    --scoreFileName {BIGWIG_IN1} {BIGWIG_IN2} {BIGWIG_IN3}
    -b 30 -a 30 --binSize 30
    --metagene
    --transcriptID gene
    --exonID CDS
    --transcript_id_designator gene_id
    -o {outfile_npz} --outFileNameMatrix {outfile_mat}
    """.split()
    cm.main(args)

    header_differences, data_differences, rowdiffdic = _compare_mat_gz(outfile_npz, exp_npz)
    assert not header_differences, f"header mismatch: {header_differences}"
    assert not data_differences, f"data mismatch: {data_differences}\nrowdiffdict: {rowdiffdic}"

    mat_match, mat_diffs = _compare_tab_files(outfile_mat, exp_mat)
    assert mat_match, f"matrix mismatch: {mat_diffs}"


def test_signal_path_expansion_and_replicate_grouping(tmp_path):
    for name in ("rep2.bw", "rep1.bw"):
        (tmp_path / name).touch()

    groups = cm._expand_signal_groups(
        [f"{tmp_path}/rep*.bw,{tmp_path}/rep1.bw"],
        "--signal",
    )

    assert groups == [[
        str(tmp_path / "rep1.bw"),
        str(tmp_path / "rep2.bw"),
        str(tmp_path / "rep1.bw"),
    ]]


def test_signal_whole_sample_placeholder_is_allowed():
    assert cm._expand_signal_groups(["none"], "--signal-minus") == [[]]


def test_signal_placeholder_within_replicates_is_rejected():
    with pytest.raises(argparse.ArgumentTypeError, match="whole-sample placeholder"):
        cm._expand_signal_groups(
            [f"{BIGWIG_IN1},none"],
            "--signal-minus",
        )


def test_replicate_label_modes():
    groups = [
        [
            "/tracks/RNA_NT_0H_RepT1.uniqMappers.minus.CPM.bw",
            "/tracks/RNA_NT_0H_RepT3.uniqMappers.minus.CPM.bw",
            "/tracks/RNA_NT_0H_RepT1.uniqMappers.plus.CPM.bw",
            "/tracks/RNA_NT_0H_RepT3.uniqMappers.plus.CPM.bw",
        ],
        [
            "/tracks/RNA_DOX_48H_RepT1.uniqMappers.minus.CPM.bw",
            "/tracks/RNA_DOX_48H_RepT3.uniqMappers.minus.CPM.bw",
            "/tracks/RNA_DOX_48H_RepT1.uniqMappers.plus.CPM.bw",
            "/tracks/RNA_DOX_48H_RepT3.uniqMappers.plus.CPM.bw",
        ],
    ]
    assert cm.build_replicate_labels(groups, "first")[0] == (
        "RNA_NT_0H_RepT1.uniqMappers.minus.CPM"
    )
    assert cm.build_replicate_labels(groups, "last")[0] == (
        "RNA_NT_0H_RepT3.uniqMappers.plus.CPM"
    )
    assert cm.build_replicate_labels(groups, "seq") == ["Sample1", "Sample2"]
    assert cm.build_replicate_labels(groups, "common") == [
        "RNA_NT_0H_uniqMappers_CPM_bw",
        "RNA_DOX_48H_uniqMappers_CPM_bw",
    ]
    assert cm.build_replicate_labels(groups, "merge")[0] == (
        "RNA_NT_0H_RepT1+RepT3_uniqMappers_minus+plus_CPM_bw"
    )
    assert cm.build_replicate_labels(groups, "smart") == ["NT_0H", "DOX_48H"]
    assert cm.build_replicate_labels(groups, "auto") == ["NT_0H", "DOX_48H"]
    concatenated = cm.build_replicate_labels(groups, "cat")[0]
    assert "RNA_NT_0H_RepT1.uniqMappers.minus.CPM" in concatenated
    assert "+RNA_NT_0H_RepT3.uniqMappers.minus.CPM" in concatenated


def test_explicit_sample_labels_override_replicate_label_mode(tmp_path):
    args = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signal", f"{BIGWIG_IN1},{BIGWIG_IN2}",
        "--replicate-labels", "seq",
        "--samplesLabel", "chosen-label",
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert args.samplesLabel == ["chosen-label"]


def test_replicate_summary_none_expands_unstranded_samples_and_labels(tmp_path):
    args = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signal", f"{BIGWIG_IN1},{BIGWIG_IN2}", BIGWIG_IN3,
        "--replicateSummary", "none", "--replicateLabels", "seq",
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert args.signal == [[BIGWIG_IN1], [BIGWIG_IN2], [BIGWIG_IN3]]
    assert args.sample_group_indices == [0, 0, 1]
    assert args.samplesLabel == ["Sample1", "Sample2", "Sample3"]

    labelled = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signal", f"{BIGWIG_IN1},{BIGWIG_IN2}", BIGWIG_IN3,
        "--replicateSummary", "none", "--samplesLabel", "RNA", "PRO",
        "-o", str(tmp_path / "labelled.gz"),
    ])
    assert labelled.samplesLabel == ["RNA_rep1", "RNA_rep2", "PRO"]


def test_replicate_summary_none_pairs_stranded_replicates_by_position(
        tmp_path, capsys):
    args = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signalPlus", f"{BIGWIG_IN1},{BIGWIG_IN2}",
        "--signalMinus", BIGWIG_IN3,
        "--replicateSummary", "none", "--samplesLabel", "RNA",
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert args.signal_plus == [[BIGWIG_IN1], [BIGWIG_IN2]]
    assert args.signal_minus == [[BIGWIG_IN3], []]
    assert args.sample_group_indices == [0, 0]
    assert args.samplesLabel == ["RNA_rep1", "RNA_rep2"]
    assert "2 plus replicates and 1 minus replicates" in capsys.readouterr().err


def test_replicate_summary_none_rejects_variation(tmp_path, capsys):
    with pytest.raises(SystemExit):
        cm.process_args([
            "reference-point", "-R", REGIONS_IN1,
            "--signal", f"{BIGWIG_IN1},{BIGWIG_IN2}",
            "--replicateSummary", "none", "--replicateVariation", "sd",
            "-o", str(tmp_path / "matrix.gz"),
        ])
    assert "each replicate is an independent sample" in capsys.readouterr().err


def test_camel_case_signal_processing_aliases(tmp_path):
    args = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signalPlus", BIGWIG_IN1,
        "--signalMinus", BIGWIG_IN2,
        "--replicateSummary", "sum",
        "--strandSummary", "mean",
        "--absolutelyNot",
        "--noNegation",
        "--replicateVariation", "none",
        "--replicateLabels", "seq",
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert args.signal_plus == [[BIGWIG_IN1]]
    assert args.signal_minus == [[BIGWIG_IN2]]
    assert args.replicate_summary == "sum"
    assert args.strand_summary == "mean"
    assert args.absolute_values == "never"
    assert args.no_negation
    assert args.replicate_variation == "none"
    assert args.replicate_labels == "seq"

    absolute_args = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signal", BIGWIG_IN1,
        "--absoluteValues", "always",
        "-o", str(tmp_path / "absolute-matrix.gz"),
    ])
    assert absolute_args.absolute_values == "always"


def test_file_parameters_with_replicates_labels_and_plot_columns(tmp_path):
    manifest = tmp_path / "signals.tsv"
    manifest.write_text(
        "signal-minus\tsignal-plus\tsamplesLabel\tscaleGroups\n"
        f"{BIGWIG_IN1},{BIGWIG_IN2}\t{BIGWIG_IN1},{BIGWIG_IN2}\tRNA_NT\tRNA\n"
        f"{BIGWIG_IN1},{BIGWIG_IN2}\t{BIGWIG_IN1},{BIGWIG_IN2}\tRNA_DOX48\tRNA\n"
        f"{BIGWIG_IN1},{BIGWIG_IN2}\t{BIGWIG_IN1},{BIGWIG_IN2}\tPS_NT\tPS\n"
        f"{BIGWIG_IN1},{BIGWIG_IN2}\t{BIGWIG_IN1},{BIGWIG_IN2}\tPS_DOX48\tPS\n"
    )
    regions_manifest = tmp_path / "regions.tsv"
    regions_manifest.write_text(
        "regions\tregionsLabel\tupstream\tdownstream\treferencePoint\t"
        "sortRegions\tbinSize\tsortUsingSamples\tsortUsing\n"
        f"{REGIONS_IN1}\tSelectedGenes\t1000\t1000\tTSS\t"
        "descend\t2\t1\tmean\n"
    )
    args = cm.process_args([
        "reference-point",
        "--sense", "--antisense",
        "--fileParameters", str(manifest), str(regions_manifest),
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert args.signal_minus == [[BIGWIG_IN1, BIGWIG_IN2]] * 4
    assert args.signal_plus == [[BIGWIG_IN1, BIGWIG_IN2]] * 4
    assert args.samplesLabel == ["RNA_NT", "RNA_DOX48", "PS_NT", "PS_DOX48"]
    assert args.regionsFileName == [REGIONS_IN1]
    assert args.beforeRegionStartLength == 1000
    assert args.afterRegionStartLength == 1000
    assert args.referencePoint == "TSS"
    assert args.sortRegions == "descend"
    assert args.binSize == 2


def test_compute_matrix_stores_manifest_region_labels(tmp_path):
    output = str(tmp_path / "matrix.gz")
    labels = ['Down "genes"', "Up \\ genes"]
    manifest = tmp_path / "regions.tsv"
    manifest.write_text(
        f"regionsFileName\tregionsLabel\n{REGIONS_IN1}\t{labels[0]}\n{REGIONS_IN2}\t{labels[1]}\n"
    )
    cm.main([
        "reference-point", "--fileParameters", str(manifest), "--signal", BIGWIG_IN1,
        "-b", "10", "-a", "10", "--binSize", "10", "-o", output,
    ])
    header, data = _parse_mat_gz(output)
    assert header["group_labels"] == labels
    start, boundary, end = header["group_boundaries"]
    assert start == 0 < boundary < end == len(data)


def test_compute_matrix_sorts_region_groups_with_duplicate_labels(tmp_path):
    output = str(tmp_path / "matrix.gz")
    cm.main([
        "reference-point", "--regions", REGIONS_IN1, REGIONS_IN2,
        "--regionsLabel", "Genes", "Genes", "--signal", BIGWIG_IN1,
        "-b", "10", "-a", "10", "--binSize", "10",
        "--sortRegions", "descend", "-o", output,
    ])
    header, data = _parse_mat_gz(output)
    assert header["group_labels"] == ["Genes", "Genes"]
    start, boundary, end = header["group_boundaries"]
    assert start == 0 < boundary < end == len(data)


def test_regions_alias_uses_regions_file_destination(tmp_path):
    args = cm.process_args([
        "reference-point", "--regions", REGIONS_IN1,
        "--signal", BIGWIG_IN1,
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert args.regionsFileName == [REGIONS_IN1]


def test_auto_replicate_labels_are_generated_before_rust(tmp_path):
    args = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signal", f"{BIGWIG_IN1},{BIGWIG_IN2}",
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert args.samplesLabel == ["input_computeMatrix_bw1+bw2"]


def test_unequal_strand_replicates_warn_but_are_allowed(capsys, tmp_path):
    args = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signal-plus", f"{BIGWIG_IN1},{BIGWIG_IN2}",
        "--signal-minus", BIGWIG_IN1,
        "--replicate-summary", "sum",
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert len(args.signal_plus[0]) == 2
    assert len(args.signal_minus[0]) == 1
    warning = capsys.readouterr().err
    assert "2 plus replicates and 1 minus replicates" in warning
    assert "weight replicate sums" in warning


def test_variation_allows_absent_strand_placeholder(tmp_path):
    args = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signal-plus", f"{BIGWIG_IN1},{BIGWIG_IN2}",
        "--signal-minus", "none",
        "--sense", "--replicate-variation", "sd",
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert args.signal_minus == [[]]


def test_combined_variation_counts_plus_and_minus_as_independent_observations(tmp_path):
    args = cm.process_args([
        "reference-point", "-R", REGIONS_IN1,
        "--signal-plus", BIGWIG_IN1,
        "--signal-minus", BIGWIG_IN2,
        "--replicate-variation", "sd",
        "-o", str(tmp_path / "matrix.gz"),
    ])
    assert args.replicate_variation == "sd"


@pytest.mark.parametrize("missing_as_zero", [False, True])
@pytest.mark.parametrize("partial_first", [False, True])
def test_compute_matrix_handles_missing_chromosome_in_either_track(tmp_path, capfd, missing_as_zero, partial_first):
    regions = tmp_path / "regions.bed"
    regions.write_text("chrM\t20\t30\tfirst\t0\t+\nchrM\t40\t50\tsecond\t0\t+\n"
                       "chr1\t20\t30\tthird\t0\t+\n")
    tracks = []
    for name, chromosomes in [("complete", ["chr1", "chrM"]), ("partial", ["chr1"])]:
        path = str(tmp_path / f"{name}.bw")
        with pyBigWig.open(path, "w") as track:
            track.addHeader([(chrom, 100) for chrom in chromosomes])
            for chrom in chromosomes:
                track.addEntries([chrom], [0], ends=[100], values=[2.0])
        tracks.append(path)
    if partial_first:
        tracks.reverse()
    output = str(tmp_path / "matrix.gz")
    args = [
        "reference-point", "-R", str(regions), "-S", *tracks,
        "-b", "0", "-a", "10", "--binSize", "10", "--sortRegions", "keep", "-o", output,
    ]
    if missing_as_zero:
        args.append("--missingDataAsZero")

    cm.main(args)

    _, data = _parse_mat_gz(output)
    expected = np.array([[2.0, np.nan], [2.0, np.nan], [2.0, 2.0]])
    np.testing.assert_allclose(data, expected[:, ::-1] if partial_first else expected)
    assert capfd.readouterr().err.count("Chromosome 'chrM' is absent") == 1


def test_compute_matrix_replicate_mean_and_sd():
    _, legacy_file = tempfile.mkstemp(suffix=".gz")
    _, signal_file = tempfile.mkstemp(suffix=".gz")
    _, variation_file = tempfile.mkstemp(suffix=".gz")

    common = f"""
    reference-point --regionsFileName {REGIONS_IN1}
    -b 20 -a 20 --binSize 10
    """.split()
    cm.main(common + ["-S", BIGWIG_IN1, BIGWIG_IN2, "-o", legacy_file])
    cm.main(common + [
        "--signal", f"{BIGWIG_IN1},{BIGWIG_IN2}",
        "--replicate-variation", "sd",
        "--outFileNameVariation", variation_file,
        "-o", signal_file,
    ])

    legacy_header, legacy_data = _parse_mat_gz(legacy_file)
    signal_header, signal_data = _parse_mat_gz(signal_file)
    variation_header, variation_data = _parse_mat_gz(variation_file)
    assert variation_header["sample_labels"] == signal_header["sample_labels"]
    bins = legacy_header["sample_boundaries"][1]
    for legacy_row, signal_row, variation_row in zip(
        np.asarray(legacy_data), np.asarray(signal_data), np.asarray(variation_data)
    ):
        replicates = np.stack((legacy_row[:bins], legacy_row[bins:]), axis=0)
        valid = np.isfinite(replicates)
        counts = valid.sum(axis=0)
        totals = np.where(valid, replicates, 0.0).sum(axis=0)
        expected_signal = np.divide(
            totals,
            counts,
            out=np.full(bins, np.nan),
            where=counts > 0,
        )
        expected_variation = np.full(bins, np.nan)
        both = counts == 2
        expected_variation[both] = np.abs(
            replicates[0, both] - replicates[1, both]
        ) / np.sqrt(2.0)
        np.testing.assert_allclose(signal_row, expected_signal, equal_nan=True)
        np.testing.assert_allclose(variation_row, expected_variation, equal_nan=True)


def test_compute_matrix_replicate_sum():
    _, legacy_file = tempfile.mkstemp(suffix=".gz")
    _, signal_file = tempfile.mkstemp(suffix=".gz")
    common = f"""
    reference-point --regionsFileName {REGIONS_IN1}
    -b 20 -a 20 --binSize 10
    """.split()
    cm.main(common + ["-S", BIGWIG_IN1, "-o", legacy_file])
    cm.main(common + [
        "--signal", f"{BIGWIG_IN1},{BIGWIG_IN1}",
        "--replicate-summary", "sum",
        "-o", signal_file,
    ])

    _, legacy_data = _parse_mat_gz(legacy_file)
    _, signal_data = _parse_mat_gz(signal_file)
    np.testing.assert_allclose(
        np.asarray(signal_data),
        np.asarray(legacy_data) * 2,
        equal_nan=True,
    )


def test_compute_matrix_replicate_none_matches_space_separated_samples(tmp_path):
    legacy_file = str(tmp_path / "legacy.gz")
    signal_file = str(tmp_path / "signal.gz")
    common = [
        "reference-point", "--regionsFileName", REGIONS_IN1,
        "-b", "20", "-a", "20", "--binSize", "10",
    ]
    cm.main(common + ["-S", BIGWIG_IN1, BIGWIG_IN2, "-o", legacy_file])
    cm.main(common + [
        "--signal", f"{BIGWIG_IN1},{BIGWIG_IN2}",
        "--replicateSummary", "none", "--replicateLabels", "seq",
        "-o", signal_file,
    ])

    _, legacy_data = _parse_mat_gz(legacy_file)
    header, signal_data = _parse_mat_gz(signal_file)
    np.testing.assert_allclose(signal_data, legacy_data, equal_nan=True)
    assert header["sample_labels"] == ["Sample1", "Sample2"]
    assert header["sample_parent_indices"] == [0, 1]
    assert header["sample_group_indices"] == [0, 0]
    assert header["replicate_summary"] == "none"


def test_replicate_none_preserves_replicate_and_strand_metadata(tmp_path):
    output = str(tmp_path / "stranded.gz")
    cm.main([
        "reference-point", "-R", REGIONS_IN1,
        "--signalPlus", f"{BIGWIG_IN1},{BIGWIG_IN2}",
        "--signalMinus", f"{BIGWIG_IN1},{BIGWIG_IN2}",
        "--replicateSummary", "none", "--samplesLabel", "RNA",
        "--sense", "--antisense", "-b", "20", "-a", "20",
        "--binSize", "10", "-o", output,
    ])
    header, _ = _parse_mat_gz(output)
    assert header["sample_labels"] == [
        "RNA_rep1_sense", "RNA_rep1_antisense",
        "RNA_rep2_sense", "RNA_rep2_antisense",
    ]
    assert header["sample_parent_indices"] == [0, 0, 1, 1]
    assert header["sample_group_indices"] == [0, 0, 0, 0]


def test_compute_matrix_sense_and_antisense_are_separate_samples():
    _, output_file = tempfile.mkstemp(suffix=".gz")
    _, legacy_file = tempfile.mkstemp(suffix=".gz")
    common = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    -b 20 -a 20 --binSize 10
    """.split()
    cm.main(common + ["-S", BIGWIG_IN1, BIGWIG_IN2, "-o", legacy_file])
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --signal-plus {BIGWIG_IN1}
    --signal-minus {BIGWIG_IN2}
    --sense --antisense
    --samplesLabel sample1
    -b 20 -a 20 --binSize 10
    -o {output_file}
    """.split()
    cm.main(args)

    header, data = _parse_mat_gz(output_file)
    legacy_header, legacy_data = _parse_mat_gz(legacy_file)
    assert header["sample_labels"] == ["sample1_sense", "sample1_antisense"]
    bins = legacy_header["sample_boundaries"][1]
    with open(REGIONS_IN1) as regions_file:
        strands = [line.rstrip().split("\t")[5] for line in regions_file]
    for strand, row, legacy_row in zip(strands, np.asarray(data), np.asarray(legacy_data)):
        plus = legacy_row[:bins]
        minus = legacy_row[bins:]
        sense = row[:bins]
        antisense = row[bins:]
        if strand == "-":
            np.testing.assert_allclose(sense, np.abs(minus), equal_nan=True)
            np.testing.assert_allclose(antisense, -plus, equal_nan=True)
        else:
            np.testing.assert_allclose(sense, plus, equal_nan=True)
            np.testing.assert_allclose(antisense, -np.abs(minus), equal_nan=True)


def test_replicate_variation_rejects_singletons():
    _, output_file = tempfile.mkstemp(suffix=".gz")
    args = f"""
    reference-point
    --regionsFileName {REGIONS_IN1}
    --signal {BIGWIG_IN1}
    --replicate-variation sem
    -o {output_file}
    """.split()
    with pytest.raises(SystemExit):
        cm.process_args(args)
