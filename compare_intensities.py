#!/usr/bin/env python3
"""
Compare experimental intensities from CSV with calculated values from fort.36.

Usage:
    python compare_intensities.py [options]

Options:
    --exp_file  Path to the experimental CSV file (default: input/Intensities_exp.csv)
    --calc_file Path to the calculated file (default: input/fort.36)
    --calc_format  Format of the calculated file: 'fort36' (DVR3D fort.36-like line list,
                   triatomics; default) or 'duo' (DUO program output, diatomics). The
                   experimental CSV format and the matching rule follow the chosen format.
    --freq_tol  Absolute frequency tolerance in cm^-1 (default: 0.01)
    --int_tol   Relative intensity tolerance (default: 0.5; fort36 format only)

    --rel_weights  Switch on the per-transition precision labelling. Each transition
                   is labelled by the precision of its initial and final states, where a
                   state is high-precision (HP) when its per-transition experimental error
                   dE = unc * sqrt(#lines) <= 0.001 cm^-1 and low-precision (LP) otherwise.
                   The precision of the states is taken from the experimental energy-level
                   file (see --energy_file) via the sdcalcs API.
    --eps         Tolerance (cm^-1) used to match a calculated state energy (from fort.36)
                   to an experimental level; only used with --rel_weights (default: 0.05)
    --energy_file Path to the experimental energy-level file with uncertainties, in the
                    N2O layout 'v1 l v2 sym J E unc #lines'
                    (default: input/EnergyLevels_100_n2o.txt); only used with --rel_weights
    --sd_table    (DUO format only) print an additional per-band table with
                    sd = sqrt(sum(d^2) / N) computed from the relative intensity
                    differences, in the form 'Band Sd'
 """
import bisect
import csv
import math
import os
import re
import sys
import argparse
from collections import defaultdict


def _import_sdcalcs():
    """
    Import the read-only 'sdcalcs' package from the sibling 'sd_calcs' project.

    The two projects are expected to be siblings (../sd_calcs relative to this file).
    The path is added to sys.path on the fly so the package can be imported without
    modifying or installing the sd_calcs project.
    """
    script_dir = os.path.dirname(os.path.abspath(__file__))
    candidate = os.path.normpath(os.path.join(script_dir, '..', 'sd_calcs'))
    if os.path.isdir(os.path.join(candidate, 'sdcalcs')) and candidate not in sys.path:
        sys.path.insert(0, candidate)
    import sdcalcs
    return sdcalcs


def build_level_index(energy_file, dE_th=0.001):
    """
    Parse the experimental energy-level file and classify every level as
    high-precision (HP) or low-precision (LP) using the sdcalcs API.

    Returns a dict mapping (J, sym_char) -> list of (E, is_hp) sorted by E, where
    sym_char is 'e' or 'f'.
    """
    sdcalcs = _import_sdcalcs()
    # The level file only needs the levels actually present; a generous J range
    # guarantees nothing is filtered out (filter_Jlist_lines keeps J in J_list).
    J_list = [str(J) for J in range(0, 200)]
    states_exp = sdcalcs.ExpFormatN2O(energy_file, J_list, 4).parse_file()
    sdcalcs.assign_precision_weights(states_exp, dE_th, 1.0)

    lev_index = defaultdict(list)
    for st in states_exp:
        # ExpFormatN2O maps 'e' -> SymType.A1 (1) and 'f' -> SymType.A2 (2)
        sym_char = 'e' if st.sym == 1 else 'f'
        lev_index[(st.J, sym_char)].append((st.E, st.is_hp))
    for key in lev_index:
        lev_index[key].sort(key=lambda x: x[0])
    return lev_index


def find_level(lev_index, J, sym_char, E_target, eps):
    """
    Find the experimental level with the given (J, symmetry) whose energy is closest
    to E_target. Returns (abs_diff, is_hp, E) when the closest level lies within
    `eps` of E_target, otherwise None.
    """
    candidates = lev_index.get((J, sym_char), [])
    if not candidates:
        return None
    energies = [c[0] for c in candidates]
    i = bisect.bisect_left(energies, E_target)
    best = None
    for j in (i - 1, i):
        if 0 <= j < len(candidates):
            E, is_hp = candidates[j]
            d = abs(E - E_target)
            if best is None or d < best[0]:
                best = (d, is_hp, E)
    if best is None or best[0] > eps:
        return None
    return best


def _match_precision(cols, lev_index, eps):
    """
    Given a matched fort.36 row (list of string columns), resolve its initial and
    final states to experimental levels and return the precision label.

    fort.36 column layout (1-indexed as documented):
        2 -> J_final, 3 -> sym_final (0=e, 1=f), 5 -> J_initial, 6 -> sym_initial,
        8 -> E_final, 9 -> E_initial, 10 -> frequency.

    Returns (label, details):
        label is one of 'HP (HP/HP)', 'LP (LP/LP)', 'Mixed (HP/LP)', 'Mixed (LP/HP)'
        when both states are resolved, or 'Unresolved (<init>/<fin>)' when at least one
        state cannot be matched to an experimental level within `eps` — where each of
        <init>/<fin> is 'HP', 'LP' (when that state was found) or 'NA' (when it was not
        found), e.g. 'Unresolved (HP/NA)'.
        details is a dict describing the calculated state energies (used for warnings).
    """
    def _state_str(found):
        if found is None:
            return 'NA'
        return 'HP' if found[1] else 'LP'

    try:
        J_final = int(cols[1]); sym_final = 'e' if int(cols[2]) == 0 else 'f'
        J_initial = int(cols[4]); sym_initial = 'e' if int(cols[5]) == 0 else 'f'
        E_final = float(cols[7]); E_initial = float(cols[8])
    except (ValueError, IndexError):
        return 'Unresolved (NA/NA)', {'error': 'cannot parse fort.36 row columns',
                                      'fin': None, 'ini': None}

    fin = find_level(lev_index, J_final, sym_final, E_final, eps)
    ini = find_level(lev_index, J_initial, sym_initial, E_initial, eps)

    details = {
        'J_final': J_final, 'sym_final': sym_final, 'E_final': E_final, 'fin': fin,
        'J_initial': J_initial, 'sym_initial': sym_initial, 'E_initial': E_initial, 'ini': ini,
    }
    init_str = _state_str(ini)
    fin_str = _state_str(fin)
    if fin is None or ini is None:
        return f'Unresolved ({init_str}/{fin_str})', details

    if init_str == 'HP' and fin_str == 'HP':
        label = 'HP (HP/HP)'
    elif init_str == 'LP' and fin_str == 'LP':
        label = 'LP (LP/LP)'
    elif init_str == 'HP' and fin_str == 'LP':
        label = 'Mixed (HP/LP)'
    else:
        label = 'Mixed (LP/HP)'
    return label, details


def _print_label_stats(name, group):
    """Print the count and unweighted sd of the relative intensity differences for a
    group of comparison rows (row[5] = rel_diff)."""
    n = len(group)
    if n == 0:
        print(f"  {name:<20}: N = 0")
        return
    valid = [r[5] for r in group if r[5] is not None and r[5] != float('inf')]
    if valid:
        sd_g = math.sqrt(sum(d ** 2 for d in valid) / len(valid))
        print(f"  {name:<20}: N = {n}, sd = {sd_g:.4f}% "
              f"(over {len(valid)} with a valid relative difference)")
    else:
        print(f"  {name:<20}: N = {n}")


def parse_label(label):
    """
    Parse a CSV label like 'P10e' or 'R0e' into components.
    
    Returns: (branch, J_initial, symmetry)
    - branch: 'P' or 'R'
    - J_initial: int, initial rotational quantum number
    - symmetry: 'e' or 'f'
    """
    label = label.strip()
    match = re.match(r'^([PR])(\d+)(e|f)$', label, re.IGNORECASE)
    if not match:
        raise ValueError(f"Cannot parse label: '{label}'")
    
    branch = match.group(1).upper()
    J_initial = int(match.group(2))
    symmetry = match.group(3).lower()
    
    return branch, J_initial, symmetry


def calculate_J_final(branch, J_initial):
    """
    Calculate final J quantum number based on branch type.
    
    P branch: J decreases by 1 (J_final = J_initial - 1)
    R branch: J increases by 1 (J_final = J_initial + 1)
    """
    if branch == 'P':
        return J_initial - 1
    elif branch == 'R':
        return J_initial + 1
    else:
        raise ValueError(f"Unknown branch type: {branch}")


def parse_csv(csv_file):
    """
    Parse the experimental intensities CSV file.
    
    Returns: list of (label, frequency, intensity)
    """
    data = []
    with open(csv_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            
            # Split by comma
            parts = [p.strip() for p in line.split(',')]
            if len(parts) < 3:
                continue
            
            label = parts[0].strip()
            try:
                frequency = float(parts[1])
                intensity = float(parts[2])
                data.append((label, frequency, intensity))
            except ValueError:
                continue
    
    return data


def parse_fort36(fort36_file):
    """
    Parse the fort.36 file and build an index for fast lookup.
    
    Returns: dict mapping (col1, col2, col5) -> list of (col10, col12, full_cols)
    """
    index = defaultdict(list)
    
    with open(fort36_file, 'r') as f:
        for line_num, line in enumerate(f, 1):
            cols = line.split()
            if len(cols) < 14:
                continue
            
            try:
                col1 = int(cols[0])  # symmetry: 0=e, 1=f
                col2 = int(cols[1])  # J_final
                col5 = int(cols[4])  # J_initial
                col10 = float(cols[9])  # transition frequency
                col12 = float(cols[11])  # intensity
            except (ValueError, IndexError):
                continue
            
            key = (col1, col2, col5)
            index[key].append((col10, col12, cols))
    
    return index


def relative_intensity_diff(calc_int, exp_int):
    """
    Relative intensity difference |calc - exp| / exp.
    
    Returns float('inf') when the experimental intensity is zero but the
    calculated one is not (a perfect mismatch), and 0.0 when both are zero.
    """
    if exp_int == 0:
        return 0.0 if calc_int == 0 else float('inf')
    return abs(calc_int - exp_int) / exp_int


def find_matching_entry(J_initial, J_final, symmetry, frequency, intensity, 
                        fort36_index, freq_tol, int_tol):
    """
    Find the matching fort.36 entry for a given CSV entry.

    Both tolerances act as hard filters:
      - freq_tol: absolute wavenumber tolerance (cm^-1) on column 10
      - int_tol: relative intensity tolerance on column 12

    Among the candidates that pass both filters, the one with the smallest
    combined relative frequency + intensity difference is selected.
    If no candidate passes both filters, no match is returned.

    Returns: (matched_cols, col10, col12) or (None, None, None)
    """
    # Convert symmetry to column value: 'e' -> 0, 'f' -> 1
    col1_sym = 0 if symmetry == 'e' else 1
    
    key = (col1_sym, J_final, J_initial)
    
    if key not in fort36_index:
        return None, None, None
    
    candidates = fort36_index[key]
    
    # Hard filter 1: frequency (absolute difference in wavenumbers)
    freq_valid = []
    for col10, col12, cols in candidates:
        if abs(col10 - frequency) <= freq_tol:
            freq_valid.append((col10, col12, cols))
    
    if not freq_valid:
        nearest = min(candidates, key=lambda c: abs(c[0] - frequency))
        print(f"  Warning: No fort.36 candidate for {symmetry}{J_initial} within "
              f"{freq_tol:.4f} cm^-1 of {frequency:.4f} cm^-1. "
              f"Nearest candidate is at {nearest[0]:.4f} cm^-1 "
              f"(offset {abs(nearest[0]-frequency):.4f}), int={nearest[1]:.3E}.")
        return None, None, None
    
    # Hard filter 2: intensity (relative difference)
    valid = []
    for col10, col12, cols in freq_valid:
        rel_int = relative_intensity_diff(col12, intensity)
        if rel_int <= int_tol:
            valid.append((col10, col12, cols, rel_int))
    
    if not valid:
        best = min(freq_valid, key=lambda c: abs(c[0] - frequency))
        print(f"  Warning: All frequency-valid candidates for {symmetry}{J_initial} "
              f"fail intensity tolerance {int_tol:.2f}. "
              f"Best candidate: col10={best[0]:.4f}, col12={best[1]:.3E} "
              f"vs experimental intensity {intensity:.3E}.")
        return None, None, None
    
    # Score among valid candidates: smallest combined relative difference wins
    best_match = None
    best_score = float('inf')
    
    for col10, col12, cols, rel_int in valid:
        rel_freq = abs(col10 - frequency) / frequency if frequency != 0 else 0.0
        score = rel_freq + rel_int
        if score < best_score:
            best_score = score
            best_match = (cols, col10, col12)
    
    return best_match


def create_comparison_table(csv_data, fort36_index, freq_tol, int_tol,
                            lev_index=None, eps=0.05, unresolved=None):
    """
    Create a comparison table matching CSV entries with fort.36 data.

    When `lev_index` is provided (i.e. the --rel_weights precision labelling is on),
    each successfully matched transition is additionally labelled by the precision
    (HP/LP) of its initial and final states. Transitions that match a fort.36 row but
    whose state pair cannot be resolved to experimental levels within `eps` are
    labelled 'Unresolved' and appended to `unresolved` (for warnings).

    Returns: list of (label, csv_freq, csv_int, fort36_freq, fort36_int, rel_diff, prec_label)
    where prec_label is None when the precision labelling is off.
    """
    results = []

    for label, csv_freq, csv_int in csv_data:
        try:
            branch, J_initial, symmetry = parse_label(label)
        except ValueError as e:
            print(f"Error parsing label '{label}': {e}")
            results.append((label, csv_freq, csv_int, None, None, None, None, None))
            continue

        J_final = calculate_J_final(branch, J_initial)

        matched_cols, fort36_freq, fort36_int = find_matching_entry(
            J_initial, J_final, symmetry, csv_freq, csv_int,
            fort36_index, freq_tol, int_tol
        )

        if matched_cols is None:
            print(f"No match found for {label} (J_initial={J_initial}, J_final={J_final}, sym={symmetry})")
            results.append((label, csv_freq, csv_int, None, None, None, None, None))
            continue

        # Calculate relative difference: (I_exp / I_calc - 1) * 100
        if fort36_int != 0:
            rel_diff = (csv_int / fort36_int - 1) * 100
        else:
            rel_diff = float('inf')

        # Optional precision labelling of the initial/final states
        prec_label = None
        if lev_index is not None:
            prec_label, details = _match_precision(matched_cols, lev_index, eps)
            if details.get('fin') is None or details.get('ini') is None:
                if unresolved is not None:
                    unresolved.append((label, csv_freq, details))

        results.append((label, csv_freq, csv_int, fort36_freq, fort36_int, rel_diff, prec_label, None))

    return results


# ---------------------------------------------------------------------------
# DUO format (diatomics)
# ---------------------------------------------------------------------------
#
# The DUO program prints an intensity table whose header line reads
# 'Linestrength S(f<-i) [Debye**2], ... Intensities [cm/mol]' and which ends
# at the first 'done' line. Each data line looks like:
#
#   1.0  A"    <-  0.0  A'    R       3.845033 <-      0.000000      3.845033   \
#   3.30665943E-02   1.96503727E-07   9.12207979E-24 (  1   0  0   0.0   0.0 )<- \
#   (  1   0  0   0.0   0.0 )
#
# i.e.  J_f Gamma_f <- J_i Gamma_i  Typ  Ei <- Ef  nu_if  S(f<-i)  A(if)  I(f<-i)
#       followed by two state groups '(State v lambda sigma omega)'.
#
# Only a few fields are needed for the comparison (1-based "data" columns, i.e.
# ignoring the '<-' separator tokens):
#     col 3  -> J_i   (initial rotational quantum number)
#     col 5  -> Typ   (R or P)
#     col 8  -> nu_if (transition frequency, cm^-1)
#     col 11 -> I(f<-i) (intensity, cm/mol)
#     col 13 -> v_f   (final vibrational quantum number, 2nd field of the 1st state group)
#     col 18 -> v_i   (initial vibrational quantum number, 2nd field of the 2nd state group)
_DUP_STATE_RE = re.compile(r'\(([^)]*)\)')
_DUP_HEADER_MARKER = 'Linestrength S(f<-i)'


def _normalize_dash(s):
    """Replace Unicode en/em dashes with an ASCII hyphen (experimental band labels
    mix '2--0' with '2–-0')."""
    return s.replace('\u2013', '-').replace('\u2014', '-')


def parse_band(band):
    """Parse a vibrational-band label such as '2--0' (or '2\u2013-0') into
    (v_f, v_i). Returns None when the label cannot be parsed."""
    parts = _normalize_dash(band.strip()).split('--')
    if len(parts) != 2:
        return None
    try:
        return int(parts[0]), int(parts[1])
    except ValueError:
        return None


def parse_line_label(line):
    """Parse a DUO line label such as 'R0' or 'P10' into (typ, J_i).
    Returns None when the label cannot be parsed."""
    m = re.match(r'^([PR])(\d+)$', line.strip(), re.IGNORECASE)
    if not m:
        return None
    return m.group(1).upper(), int(m.group(2))


def parse_duo_exp(csv_file):
    """
    Parse the DUO experimental CSV. Expected columns:
        Band, Line, f, S_exp
    (a header row is tolerated and skipped). Returns a list of
    (band, line, frequency, intensity).
    """
    data = []
    with open(csv_file, 'r', newline='') as f:
        for row in csv.reader(f):
            if len(row) < 4:
                continue
            band, line = row[0].strip(), row[1].strip()
            try:
                frequency = float(row[2])
                intensity = float(row[3])
            except ValueError:
                continue  # header or malformed row
            data.append((band, line, frequency, intensity))
    return data


def parse_duo_calc(duo_file):
    """
    Parse the intensity table from a DUO output file (the block that starts right
    after the 'Linestrength S(f<-i) ...' header line and ends before the first
    'done' line).

    Returns: dict mapping (v_f, v_i, typ, J_i) -> list of (nu_if, intensity).
    """
    index = defaultdict(list)
    in_table = False
    with open(duo_file, 'r') as f:
        for line in f:
            stripped = line.strip()
            if not in_table:
                if _DUP_HEADER_MARKER in stripped:
                    in_table = True
                continue
            if stripped == 'done':
                break
            if not stripped:
                continue
            groups = _DUP_STATE_RE.findall(stripped)
            if len(groups) != 2:
                continue  # e.g. the column-header line, which has no state groups
            main = _DUP_STATE_RE.sub(' ', stripped)
            toks = [t for t in main.split() if t != '<-']
            if len(toks) < 11:
                continue
            try:
                J_i = int(float(toks[2]))
                typ = toks[4]
                nu_if = float(toks[7])
                intensity = float(toks[10])
                v_f = int(groups[0].split()[1])
                v_i = int(groups[1].split()[1])
            except (ValueError, IndexError):
                continue
            index[(v_f, v_i, typ, J_i)].append((nu_if, intensity))
    return index


def find_duo_match(v_f, v_i, typ, J_i, frequency, duo_index, freq_tol):
    """
    Find the DUO entry for the given (v_f, v_i, typ, J_i) whose transition
    frequency is closest to `frequency`. Returns (nu_if, intensity, within) where
    `within` is True when the nearest candidate lies within `freq_tol`; or
    (None, None, False) when no candidate exists for that transition.
    """
    candidates = duo_index.get((v_f, v_i, typ, J_i), [])
    if not candidates:
        return None, None, False
    best = min(candidates, key=lambda c: abs(c[0] - frequency))
    within = abs(best[0] - frequency) <= freq_tol
    return best[0], best[1], within


def create_duo_comparison_table(exp_data, duo_index, freq_tol, int_tol):
    """
    Create a comparison table matching DUO experimental entries (Band, Line, f,
    S_exp) against DUO calculated entries. Two lines are related when:
        Band == v_f--v_i,  Line == Typ J_i,  and  |f - nu_if| <= freq_tol.
    The band+line+frequency already identify a diatomic transition uniquely, so the
    match is never rejected on intensity; instead a soft warning is printed when the
    relative intensity difference |I_calc - I_exp| / I_exp exceeds `int_tol`.

    Returns rows with the DVR3D comparison-table layout plus a trailing band field:
    (label, csv_freq, csv_int, calc_freq, calc_int, rel_diff, None, band).
    """
    results = []
    for band, line, frequency, exp_int in exp_data:
        bv = parse_band(band)
        lv = parse_line_label(line)
        if bv is None:
            print(f"Error: cannot parse band '{band}'")
            results.append((line, frequency, exp_int, None, None, None, None, band))
            continue
        if lv is None:
            print(f"Error: cannot parse line label '{line}' (band '{band}')")
            results.append((line, frequency, exp_int, None, None, None, None, band))
            continue

        v_f, v_i = bv
        typ, J_i = lv

        nu_if, calc_int, within = find_duo_match(
            v_f, v_i, typ, J_i, frequency, duo_index, freq_tol
        )
        if nu_if is None:
            print(f"No match found for band {band} line {line} "
                  f"(v_f={v_f}, v_i={v_i}, typ={typ}, J_i={J_i})")
            results.append((line, frequency, exp_int, None, None, None, None, band))
            continue
        if not within:
            print(f"  Warning: nearest DUO candidate for band {band} line {line} is at "
                  f"{nu_if:.4f} cm^-1 (offset {abs(nu_if - frequency):.4f} cm^-1 > "
                  f"{freq_tol:.4f})")
            results.append((line, frequency, exp_int, None, None, None, None, band))
            continue

        rel_diff = (exp_int / calc_int - 1) * 100 if calc_int != 0 else float('inf')

        # Soft intensity check: keep the match, but warn when the relative intensity
        # difference exceeds int_tol (mirrors the DVR3D intensity filter, non-fatal).
        rel_int = relative_intensity_diff(calc_int, exp_int)
        if rel_int > int_tol:
            print(f"  Warning: band {band} line {line}: relative intensity difference "
                  f"{rel_int * 100:.1f}% exceeds int_tol {int_tol:.2f}")

        results.append((line, frequency, exp_int, nu_if, calc_int, rel_diff, None, band))

    return results


def format_scientific(value, precision=3):
    """Format a number in scientific notation."""
    if value is None:
        return "N/A"
    return f"{value:.{precision}E}"


def print_comparison_table(results, show_prec=False, show_band=False):
    """Print the comparison table. When `show_band` is True, a leading 'Band'
    column is prepended (DUO format); when `show_prec` is True, a trailing
    'Precision type (Initial/Final)' column is appended."""
    band_header = f"{'Band':<10} " if show_band else ''
    prec_header = f" {'Precision type (Initial/Final)':<30}" if show_prec else ''
    width = 100 + (11 if show_band else 0) + (31 if show_prec else 0)

    # Header
    print("\n" + "=" * width)
    print("COMPARISON TABLE: Experimental vs Calculated Intensities")
    print("=" * width)
    print(band_header + f"{'Label':<10} {'Freq (exp)':<15} {'Freq (calc)':<15} {'Freq diff':<12} "
          f"{'Int (exp)':<15} {'Int (calc)':<15} {'Rel Diff (%)':<15}" + prec_header)
    print("-" * width)

    for row in results:
        label, csv_freq, csv_int = row[0], row[1], row[2]
        fort36_freq, fort36_int, rel_diff = row[3], row[4], row[5]
        prec_label = row[6] if len(row) > 6 else None
        prec_str = prec_label if prec_label is not None else 'N/A'
        prec_field = f" {prec_str:<30}" if show_prec else ''
        band = row[7] if (show_band and len(row) > 7) else None
        band_field = f"{band if band is not None else 'N/A':<10} " if show_band else ''

        if fort36_freq is None or fort36_int is None:
            print(band_field + f"{label:<10} {csv_freq:<15.6f} {'N/A':<15} {'N/A':<12} "
                  f"{format_scientific(csv_int):<15} {'N/A':<15} {'N/A':<15}" + prec_field)
            continue

        freq_diff = csv_freq - fort36_freq

        print(band_field + f"{label:<10} {csv_freq:<15.6f} {fort36_freq:<15.6f} {freq_diff:<12.6f} "
              f"{format_scientific(csv_int):<15} {format_scientific(fort36_int):<15} "
              f"{rel_diff:<15.4f}" + prec_field)

    print("=" * width)


def write_table_file(results, show_prec, output_file, show_band=False):
    """
    Write the comparison table to `output_file` in tab-separated form (one row
    per line, columns separated by a single tab, with a header row). This layout
    can be pasted directly into a spreadsheet such as Excel, which auto-detects
    the tab as the column separator. When `show_band` is True, a leading 'Band'
    column is prepended (DUO format).
    """
    header = ['Label', 'Freq (exp)', 'Freq (calc)', 'Freq diff',
              'Int (exp)', 'Int (calc)', 'Rel Diff (%)']
    if show_prec:
        header.append('Precision type (Initial/Final)')
    if show_band:
        header.insert(0, 'Band')

    lines = ['\t'.join(header)]
    for row in results:
        label, csv_freq, csv_int = row[0], row[1], row[2]
        fort36_freq, fort36_int, rel_diff = row[3], row[4], row[5]
        prec_label = row[6][-6:-1] if (len(row) > 6 and row[6] is not None) else None

        if fort36_freq is None or fort36_int is None:
            fields = [label, f'{csv_freq:.6f}', 'N/A', 'N/A',
                      format_scientific(csv_int), 'N/A', 'N/A']
        else:
            rel_str = f'{rel_diff:.4f}' if rel_diff != float('inf') else 'N/A'
            fields = [label, f'{csv_freq:.6f}', f'{fort36_freq:.6f}',
                      f'{csv_freq - fort36_freq:.6f}',
                      format_scientific(csv_int), format_scientific(fort36_int),
                      rel_str]

        if show_prec:
            fields.append(prec_label if prec_label is not None else 'N/A')
        if show_band:
            band = row[7] if len(row) > 7 else None
            fields.insert(0, band if band is not None else 'N/A')
        lines.append('\t'.join(fields))

    with open(output_file, 'w') as f:
        f.write('\n'.join(lines) + '\n')


def print_band_sd_table(results):
    """
    Print an additional per-band table with sd = sqrt(sum(d^2) / N) of the relative
    intensity differences (row[5]) for the DUO format, in the form:

        Band Sd
        0--0 52.13
    """
    per_band = {}
    for row in results:
        band = row[7]
        if band is None:
            continue
        # Group by the normalised band so that e.g. '0--0' and '0\u2013-0' (en-dash)
        # are treated as the same band, as they are by the matching rule.
        parsed = parse_band(band)
        key = f'{parsed[0]}--{parsed[1]}' if parsed is not None else _normalize_dash(band.strip())
        per_band.setdefault(key, []).append(row[5])

    print("\nPer-band standard deviation (from the relative differences):")
    print(f"{'Band':<10} {'Sd':>10}")
    for band, rels in per_band.items():
        valid = [d for d in rels if d is not None and d != float('inf')]
        if valid:
            sd = math.sqrt(sum(d * d for d in valid) / len(valid))
            print(f"{band:<10} {sd:>10.2f}")
        else:
            print(f"{band:<10} {'N/A':>10}")


def main():
    parser = argparse.ArgumentParser(description='Compare experimental and calculated intensities')
    parser.add_argument('--exp_file', type=str, default='input/Intensities_exp.csv',
                        help='Path to experimental CSV file (default: input/Intensities_exp.csv)')
    parser.add_argument('--calc_file', type=str, default='input/fort.36',
                        help='Path to the calculated file (default: input/fort.36)')
    parser.add_argument('--calc_format', type=str, default='fort36',
                        choices=['fort36', 'duo'],
                        help="format of the calculated file: 'fort36' (DVR3D fort.36-like line "
                             "list for triatomics; default) or 'duo' (DUO program output for "
                             "diatomics). The experimental CSV layout and the matching rule "
                             "follow the chosen format.")
    parser.add_argument('--freq_tol', type=float, default=0.01,
                        help='Absolute frequency tolerance in cm^-1 (default: 0.01)')
    parser.add_argument('--int_tol', type=float, default=0.5,
                        help='Relative intensity tolerance (default: 0.5)')
    parser.add_argument('--rel_weights', action='store_true',
                        help='label each transition by the precision (HP/LP) of its initial and '
                             'final states, using the experimental energy-level file and the '
                             'sdcalcs API. Adds a precision column, per-label counts and per-label '
                             'sd values to the output, and warns about unresolved transitions.')
    parser.add_argument('--eps', type=float, default=0.05,
                        help='tolerance (cm^-1) for matching a calculated state energy to an '
                             'experimental level; only used with --rel_weights (default: 0.05)')
    parser.add_argument('--energy_file', type=str, default='input/EnergyLevels_100_n2o.txt',
                        help='path to the experimental energy-level file with uncertainties '
                             '(N2O layout: v1 l v2 sym J E unc #lines); only used with '
                             '--rel_weights (default: input/EnergyLevels_100_n2o.txt)')
    parser.add_argument('--out_file', type=str, default=None,
                        help='if given, write the comparison table to this file as '
                             'tab-separated values (with a header row), which can be pasted '
                             'directly into a spreadsheet such as Excel')
    parser.add_argument('--sd_table', action='store_true',
                        help='(DUO format only) print an additional per-band table with '
                             'sd = sqrt(sum(d^2) / N) computed from the relative intensity '
                             'differences, in the form \'Band Sd\'')
    args = parser.parse_args()

    csv_file = args.exp_file
    calc_file = args.calc_file
    unresolved = []

    if args.calc_format == 'duo':
        if args.rel_weights:
            print("Note: --rel_weights is not applicable for the DUO format and is ignored.")
        show_prec = False
        show_band = True
        if args.sd_table:
            print("Per-band sd table: ON")

        print(f"Reading experimental CSV (DUO format): {csv_file}")
        exp_data = parse_duo_exp(csv_file)
        print(f"  Found {len(exp_data)} entries")

        print(f"Reading DUO output file: {calc_file}")
        duo_index = parse_duo_calc(calc_file)
        print(f"  Indexed {len(duo_index)} unique (v_f, v_i, typ, J_i) transitions")

        print(f"\nFrequency tolerance: {args.freq_tol}")
        print(f"Intensity tolerance (soft warning only): {args.int_tol}")

        print("\nCreating comparison table...")
        results = create_duo_comparison_table(exp_data, duo_index, args.freq_tol, args.int_tol)
    else:
        if args.sd_table:
            print("Note: --sd_table is not applicable for the fort36 format and is ignored.")
        show_prec = args.rel_weights
        show_band = False

        print(f"Reading CSV file: {csv_file}")
        csv_data = parse_csv(csv_file)
        print(f"  Found {len(csv_data)} entries")

        print(f"Reading fort.36 file: {calc_file}")
        fort36_index = parse_fort36(calc_file)
        print(f"  Indexed {len(fort36_index)} unique quantum number combinations")

        print(f"\nFrequency tolerance: {args.freq_tol}")
        print(f"Intensity tolerance: {args.int_tol}")

        # Optional precision labelling of the initial/final states
        lev_index = None
        if args.rel_weights:
            if not os.path.isfile(args.energy_file):
                print(f"ERROR: --rel_weights is on but the energy-level file "
                      f"'{args.energy_file}' does not exist.")
                sys.exit(1)
            print(f"\nPrecision labelling: ON (state-energy tolerance eps = {args.eps} cm^-1)")
            print(f"Reading energy-level file: {args.energy_file}")
            try:
                lev_index = build_level_index(args.energy_file, dE_th=0.001)
            except ImportError:
                print("ERROR: could not import the 'sdcalcs' package. Expected it in the "
                      "sibling directory '../sd_calcs' (relative to this script).")
                sys.exit(1)
            n_levels = sum(len(v) for v in lev_index.values())
            print(f"  Indexed {n_levels} experimental levels in {len(lev_index)} (J, symmetry) groups")

        print("\nCreating comparison table...")
        results = create_comparison_table(csv_data, fort36_index, args.freq_tol, args.int_tol,
                                          lev_index=lev_index, eps=args.eps, unresolved=unresolved)

    print_comparison_table(results, show_prec=show_prec, show_band=show_band)

    # Optionally write the table to a file (tab-separated, Excel-friendly)
    if args.out_file:
        write_table_file(results, show_prec, args.out_file, show_band=show_band)
        print(f"\nComparison table written to: {args.out_file}")

    # Summary statistics
    valid_results = [(r[0], r[5]) for r in results if r[5] is not None and r[5] != float('inf')]
    if valid_results:
        diffs = [abs(d) for _, d in valid_results]
        avg_diff = sum(diffs) / len(diffs)
        sd = math.sqrt(sum(d ** 2 for d in diffs) / len(diffs))
        max_diff = max(diffs)
        min_diff = min(diffs)

        print(f"\nSummary:")
        print(f"  Successfully matched: {len(valid_results)}/{len(results)} entries")
        print(f"  Average absolute relative difference: {avg_diff:.4f}%")
        print(f"  Standard deviation: {sd:.4f}%")
        print(f"  Min absolute relative difference: {min_diff:.4f}%")
        print(f"  Max absolute relative difference: {max_diff:.4f}%")

        # Per-label breakdown (only when the precision labelling is on). The four
        # resolved labels are reported individually; all 'Unresolved (…)' variants
        # are grouped together under 'Unresolved'.
        if show_prec:
            print(f"\nPrecision label breakdown (Initial/Final):")
            for lbl in ['HP (HP/HP)', 'LP (LP/LP)', 'Mixed (HP/LP)', 'Mixed (LP/HP)']:
                _print_label_stats(lbl, [r for r in results if r[6] == lbl])
            unres = [r for r in results if r[6] is not None and r[6].startswith('Unresolved')]
            _print_label_stats('Unresolved', unres)

    # Additional per-band sd table (DUO format only, requested via --sd_table)
    if args.calc_format == 'duo' and args.sd_table:
        print_band_sd_table(results)

    # Warnings for transitions that matched fort.36 but could not be resolved to a
    # pair of experimental levels within the state-energy tolerance.
    if show_prec and unresolved:
        print(f"\nWARNING: {len(unresolved)} transition(s) could not be resolved to a pair of "
              f"experimental levels (no level within {args.eps:.3f} cm^-1 of the calculated "
              f"state energy):")
        for label, freq, det in unresolved:
            missing = []
            if det.get('fin') is None:
                missing.append(f"final state (J={det['J_final']}, sym={det['sym_final']}, "
                               f"E_calc={det['E_final']:.4f} cm^-1)")
            if det.get('ini') is None:
                missing.append(f"initial state (J={det['J_initial']}, sym={det['sym_initial']}, "
                               f"E_calc={det['E_initial']:.4f} cm^-1)")
            print(f"  {label} (freq={freq:.4f} cm^-1): no experimental "
                  + " or ".join(missing))


if __name__ == '__main__':
    main()
