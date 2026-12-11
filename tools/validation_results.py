#!/usr/bin/env python3
"""Generate the results table of the validation page, and gate the run's not-run cases.

The input is the test runner's native results file and not its JUnit serialization:
the JUnit form reports a failing unbuilt test inside a skipped element with a zero
failure count, which would publish a waiver nobody wrote.

The gate refuses every not-run case that is not a disabled test carrying a waiver
file. The generator emits one row per registered case, in the order the results file
lists them. The check mode holds the page byte for byte outside the table rows, and
within them the labels, the verdicts and the row set exactly and the two figures
within a stated band, so a last-bit difference between runners cannot fail it.

Usage: tools/validation_results.py (--gate | --check PAGE | --write PAGE | --self-test)
                                   [--build-dir DIR] [--validation-dir DIR] [--results FILE]
"""
import argparse
import difflib
import io
import math
import os
import sys
import tempfile
import xml.etree.ElementTree as ET

BEGIN_MARKER = '<!-- results:begin: generated from a harness run; edit the harness, not this region -->'
END_MARKER = '<!-- results:end -->'
HEADER = ['| Component | Octave function | Worst-case digits | Max abs error | Verdict |',
          '|-----------|----------------|:-----------------:|:-------------:|:-------:|']
DISABLED = 'Disabled'
IGNORED_SIGNALS = ('time', 'step', 'sample')
NO_NUMBER = 'n/a'
INFO_PREFIX = 'info_'
CROSS_ALGORITHM = frozenset({'moesp_ident', 'n4sid_ident', 'n4sid_ident_noisy'})

# The band absorbs last-bit differences between runners and reference builds.
BAND_DIGITS = 0.5
BAND_ERROR_RATIO = 10 ** 0.5

# The two label columns the numbers cannot supply. Hand-maintained, and policed
# against the run in both directions so a new case cannot silently lose its row.
CASE_LABELS = {
    'dare_solution': ('`dare`', '`dare()`'),
    'care_solution': ('`care`', '`care()`'),
    'lqr_step_response': ('`lqr` (infinite horizon)', '`dlqr()`'),
    'lqr_finite_horizon': ('`lqr` (finite horizon)', 'backward Riccati'),
    'lqi_tracking': ('`lqi`', '`dlqr()` augmented'),
    'pid_linear_step': ('`pid` (linear PI)', '`lsim()`'),
    'pole_placement': ('`place`', '`place()`'),
    'lqr_closed_loop_settling': ('`lqr` (board closed loop)', '`dare()`, gain for `u = -Kx`'),
    'c2d_zoh': ('`discretize` (ZOH)', '`c2d()`'),
    'analysis_poles': ('`analysis` (poles)', '`pole()`, `ctrb()`, `obsv()`'),
    'tf_ss_conversion': ('`tf2ss` / `ss2tf`', '`tf2ss()`, `ss2tf()`'),
    'kalman_tracking': ('`kalman_filter`', 'time-varying KF'),
    'luenberger_observer': ('`luenberger_observer`', '`place()` on dual'),
    'butterworth_filter': ('`butterworth` (4th order)', '`butter()`, `filter()`'),
    'fir_filter': ('`fir`', '`filter()`'),
    'cubic_spline_natural': ('`cubic_spline` (natural)', '`csape()`, `ppder()`'),
    'so3_exp_log': ('`so3::exp` / `so3::log`', '`rot2q()`, `q2rot()`'),
    'batch_arx_ident': ('`batch_arx`', '`arx()`'),
    'moesp_ident': ('`moesp` (cross-algorithm)', '`n4sid()`'),
    'n4sid_ident': ('`n4sid` (noise-free)', '`n4sid()`'),
    'n4sid_ident_noisy': ('`n4sid` (noisy, MOESP weighting)', '`n4sid()`'),
}

RESULTS_TEMPLATE = ('<Site><Testing><TestList><Test>./{name}</Test></TestList>'
                    '<Test Status="{status}"><Name>{name}</Name><Results><NamedMeasurement'
                    ' name="Completion Status"><Value>{completion}</Value>'
                    '</NamedMeasurement></Results></Test></Testing></Site>')

# One synthetic input per state the gate can reach, and the exit status it owes
# each. The last state is what isolates the completion-status guard: every other
# not-run state also lacks a waiver file, so without it the two guards are only
# ever proven together and either one could be removed unnoticed.
GATE_STATES = (
    ('ran and agreed', 'passed', 'Completed', True, 0),
    ('ran and failed', 'failed', 'Failed', False, 1),
    ('waived, waiver file present', 'notrun', DISABLED, True, 0),
    ('waived, waiver file absent', 'notrun', DISABLED, False, 1),
    ('registered but never built', 'notrun', 'Required Files Missing', False, 1),
    ('test command absent', 'notrun', 'Unable to find executable', False, 1),
    ('skipped at runtime', 'notrun', 'SKIP_REGULAR_EXPRESSION_MATCHED', False, 1),
    ('never built, waiver present', 'notrun', 'Required Files Missing', True, 1),
)

DARE_ROW = '| `dare` | `dare()` | 13.6 | 1.04e-12 | PASS |'

def moesp_row(digits='10.9', error='1.72e-13', verdict='PASS', component='`moesp` (cross-algorithm)'):
    return f'| {component} | `n4sid()` | {digits} | {error} | {verdict} |'

def page(rows, prose='Prose before the region.', end=END_MARKER):
    return '\n'.join([prose, BEGIN_MARKER, *HEADER, *rows, end, 'Prose after the region.']) + '\n'

# A committed page, a regenerated one, and the exit status the comparison owes the pair.
CHECK_STATES = (
    ('identical tables', page([DARE_ROW, moesp_row()]), page([DARE_ROW, moesp_row()]), 0),
    ('observed runner drift', page([moesp_row()]), page([moesp_row('10.5', '1.95e-13')]), 0),
    ('rendering change only', page([moesp_row()]), page([moesp_row('10.9', '1.7e-13')]), 0),
    ('digits 0.5 apart', page([moesp_row()]), page([moesp_row('10.4')]), 0),
    ('digits 0.6 apart', page([moesp_row()]), page([moesp_row('10.3')]), 1),
    ('error ratio 3.16', page([moesp_row(error='1.00e-13')]), page([moesp_row(error='3.16e-13')]), 0),
    ('error ratio 3.3', page([moesp_row(error='1.0e-13')]), page([moesp_row(error='3.3e-13')]), 1),
    ('error ratio 3.3, reversed', page([moesp_row(error='3.3e-13')]), page([moesp_row(error='1.0e-13')]), 1),
    ('verdict PASS to FAIL', page([moesp_row()]), page([moesp_row(verdict='FAIL')]), 1),
    ('row missing', page([DARE_ROW, moesp_row()]), page([moesp_row()]), 1),
    ('row extra', page([moesp_row()]), page([DARE_ROW, moesp_row()]), 1),
    ('component label changed', page([moesp_row()]), page([moesp_row(component='`n4sid`')]), 1),
    ('row order changed', page([DARE_ROW, moesp_row()]), page([moesp_row(), DARE_ROW]), 1),
    ('two zero errors', page([moesp_row(error='0.00e+00')]), page([moesp_row(error='0.0e+00')]), 0),
    ('zero against 1e-16', page([moesp_row(error='0.00e+00')]), page([moesp_row(error='1.00e-16')]), 1),
    ('not run on both sides', page([moesp_row('not run', 'not run', 'WAIVED, a reason')]),
     page([moesp_row('not run', 'not run', 'WAIVED, a reason')]), 0),
    ('not run against a figure', page([moesp_row(NO_NUMBER, NO_NUMBER, 'FAIL')]),
     page([moesp_row(error=NO_NUMBER, verdict='FAIL')]), 1),
    ('prose outside the rows', page([moesp_row()]), page([moesp_row()], prose='Edited prose.'), 1),
    ('end marker edited', page([moesp_row()], end='<!-- results:stop -->'), page([moesp_row()]), 1),
)

INFO_ROW = '| info_Re_11 | 2.66e-05 | 0 | 0 | 0 | 0 | 2.1 | 0 | INFO |\n'

# A case, the digits and error its gating row carries, any information-only row before it, and the
# two figures the case's table row must show.
RENDER_STATES = (
    ('cross-algorithm row floored', 'moesp_ident', '10.98', '1.7249e-13', '', '10.9 | 1.7e-13'),
    ('ordinary row rounded', 'dare_solution', '10.98', '1.7249e-13', '', '11.0 | 1.72e-13'),
    ('information-only row skipped', 'n4sid_ident_noisy', '10.98', '1.7249e-13', INFO_ROW, '10.9 | 1.7e-13'),
)

def find_results(build_dir):
    """Locate the results file of the most recent run under a build directory."""
    testing = os.path.join(build_dir, 'Testing')
    if not os.path.isdir(testing):
        sys.exit(f'{testing}: no results directory; run the harness first')
    return os.path.join(testing, open(os.path.join(testing, 'TAG')).readline().strip(), 'Test.xml')

def load_entries(path):
    """Return (name, status, completion status) per case, in registration order."""
    testing = ET.parse(path).getroot().find('Testing')
    outcomes = {}
    for test in testing.findall('Test'):
        completion = [m.findtext('Value') for m in test.iter('NamedMeasurement')
                      if m.get('name') == 'Completion Status']
        outcomes[test.findtext('Name')] = (test.get('Status'), completion[0].strip())
    names = [entry.text.rsplit('/', 1)[-1] for entry in testing.find('TestList')]
    return [(name, *outcomes[name]) for name in names if name in outcomes]

def waiver_path(cases_dir, name):
    return os.path.join(cases_dir, name, 'waiver.cfg')

def waiver_reason(path):
    """Return a waiver's reason verbatim, with the format's optional quotes stripped."""
    for line in open(path):
        if line.startswith('WAIVER_REASON='):
            return line.split('=', 1)[1].strip().strip('"')
    return ''

def run_gate(entries, cases_dir):
    """The run's accounting: every not-run case must be a waived one, and none may disagree."""
    failures = []
    for name, status, completion in entries:
        if status == 'failed':
            failures.append(f'{name}: the run reports it failed')
        elif status != 'notrun':
            continue
        elif completion != DISABLED:
            failures.append(f'{name}: did not run and is not waived, '
                            f'and its completion status was "{completion}"')
        elif not os.path.exists(waiver_path(cases_dir, name)):
            failures.append(f'{name}: is a disabled test carrying no waiver file at '
                            f'{waiver_path(cases_dir, name)}')
    for message in failures:
        print(message, file=sys.stderr)
    return 1 if failures else 0

def read_report(path):
    """Return a report's verdict and the digits and error of its least-agreeing gating signal."""
    verdict, worst = '', None
    for line in open(path):
        if '**Verdict**' in line:
            verdict = 'PASS' if '**PASS**' in line else 'FAIL'
            continue
        cells = [cell.strip() for cell in line.strip().strip('|').split('|')]
        if len(cells) < 8 or cells[0] in IGNORED_SIGNALS or cells[0].startswith(INFO_PREFIX):
            continue
        try:
            max_abs = float(cells[1])
            digits = 16.0 if cells[6] == 'exact' else float(cells[6])
        except ValueError:
            continue
        if worst is None or digits < worst[0]:
            worst = (digits, max_abs)
    return verdict, worst

def build_row(name, status, completion, cases_dir):
    """One table row for one case, or an exit naming the case when its inputs disagree."""
    component, reference = CASE_LABELS[name]
    if status == 'notrun':
        reason = waiver_reason(waiver_path(cases_dir, name))
        return f'| {component} | {reference} | not run | not run | WAIVED, {reason} |'
    verdict = 'PASS' if status == 'passed' else 'FAIL'
    report = os.path.join(cases_dir, name, 'analysis', 'report.md')
    if not os.path.exists(report):
        if verdict == 'PASS':
            sys.exit(f'{name}: passed the run and wrote no report at {report}')
        return f'| {component} | {reference} | {NO_NUMBER} | {NO_NUMBER} | {verdict} |'
    reported, worst = read_report(report)
    if reported != verdict:
        sys.exit(f'{name}: its report says "{reported}" and the run says "{verdict}", '
                 f'so the report is stale')
    if worst is None:
        sys.exit(f'{name}: its report at {report} carries no per-signal statistics')
    digits, error = worst
    if name in CROSS_ALGORITHM:
        return f'| {component} | {reference} | {math.floor(digits * 10) / 10:.1f} | {error:.1e} | {verdict} |'
    return f'| {component} | {reference} | {digits:.1f} | {error:.2e} | {verdict} |'

def render_region(entries, cases_dir):
    """The region, after policing the label mapping against the run in both directions."""
    registered = {name for name, _, _ in entries}
    for name in sorted(registered - set(CASE_LABELS)):
        print(f'{name}: the run registered it and this script carries no label for it', file=sys.stderr)
    for name in sorted(set(CASE_LABELS) - registered):
        print(f'{name}: this script carries a label for it and the run did not register it', file=sys.stderr)
    if registered != set(CASE_LABELS):
        sys.exit(1)
    return [BEGIN_MARKER, *HEADER, *[build_row(*entry, cases_dir) for entry in entries], END_MARKER]

def replace_region(page, region):
    lines = page.splitlines()
    try:
        begin, end = lines.index(BEGIN_MARKER), lines.index(END_MARKER)
    except ValueError:
        sys.exit('the page carries no generated-region markers, or their text was edited')
    return '\n'.join(lines[:begin] + region + lines[end + 1:]) + '\n'

def split_region(text):
    """The page outside the table rows, and the rows; None when a marker is missing."""
    lines = text.splitlines(keepends=True)
    bare = [line.rstrip('\n') for line in lines]
    if BEGIN_MARKER not in bare or END_MARKER not in bare:
        return None
    first, end = bare.index(BEGIN_MARKER) + 1 + len(HEADER), bare.index(END_MARKER)
    return lines[:first] + lines[end:], bare[first:end]

def as_number(cell):
    try:
        return float(cell)
    except ValueError:
        return None

def digits_agree(old, new):
    return abs(old - new) <= BAND_DIGITS

def errors_agree(old, new):
    if old == 0 or new == 0:
        return old == new
    return max(old, new) / min(old, new) <= BAND_ERROR_RATIO

EXACT_CELLS = ((0, 'component'), (1, 'reference'), (4, 'verdict'))
BANDED_CELLS = ((2, 'digits', digits_agree, f'|delta digits| <= {BAND_DIGITS}'),
                (3, 'error', errors_agree, 'absolute-error ratio <= 10^0.5 either way'))

def row_problems(old, new):
    """What separates a committed row from its regenerated one beyond the band, one line each."""
    before, after = (row.strip().strip('|').split('|') for row in (old, new))
    if len(before) != 5 or len(after) != 5:
        return [] if old == new else [f'"{old}" became "{new}", and one of them is not a five-cell row']
    before, after = [cell.strip() for cell in before], [cell.strip() for cell in after]
    problems = [f'{before[0]}: the {label} cell "{before[i]}" became "{after[i]}" and must match exactly'
                for i, label in EXACT_CELLS if before[i] != after[i]]
    for i, label, agree, bound in BANDED_CELLS:
        x, y = as_number(before[i]), as_number(after[i])
        if before[i] == after[i]:
            continue
        if x is None or y is None:
            problems.append(f'{before[0]}: the {label} cell "{before[i]}" became "{after[i]}", '
                            f'and a cell that is not a figure on both sides must match exactly')
        elif not agree(x, y):
            problems.append(f'{before[0]}: the {label} cell {before[i]} became {after[i]}, outside {bound}')
    return problems

def region_problems(committed, fresh):
    old, new = split_region(committed), split_region(fresh)
    if old is None or new is None:
        return ['a generated-region marker is missing or its text was edited']
    problems = [] if old[0] == new[0] else ['a line outside the table rows differs and must match byte for byte']
    if len(old[1]) != len(new[1]):
        return problems + [f'the committed table has {len(old[1])} rows and the regenerated one {len(new[1])}']
    return problems + [problem for pair in zip(old[1], new[1]) for problem in row_problems(*pair)]

def compare_pages(path, committed, fresh, err=None):
    err = err or sys.stderr
    problems = region_problems(committed, fresh)
    if not problems:
        return 0
    for problem in problems:
        print(f'{path}: {problem}', file=err)
    err.writelines(difflib.unified_diff(committed.splitlines(keepends=True), fresh.splitlines(keepends=True),
                                        f'{path} (committed)', f'{path} (regenerated)'))
    print(f'{path}: the results region is stale; regenerate it with --write', file=err)
    return 1

def check_page(path, regenerated):
    return compare_pages(path, open(path).read(), regenerated)

def gate_self_test():
    """Prove the gate's verdict on every state it can reach, since no case is waived."""
    wrong = 0
    with tempfile.TemporaryDirectory() as root:
        for index, (label, status, completion, waived, expected) in enumerate(GATE_STATES):
            cases_dir = os.path.join(root, str(index), 'cases')
            os.makedirs(os.path.join(cases_dir, 'a_case'))
            if waived:
                open(waiver_path(cases_dir, 'a_case'), 'w').write(
                    'WAIVER_REASON="a synthetic reason"\nWAIVER_DATE="2026-08-06"\n')
            results = os.path.join(cases_dir, 'Test.xml')
            open(results, 'w').write(RESULTS_TEMPLATE.format(name='a_case', status=status,
                                                             completion=completion))
            actual = run_gate(load_entries(results), cases_dir)
            wrong += actual != expected
            print(f'{label:30s} completion="{completion}" expected={expected} '
                  f'actual={actual} {"OK" if actual == expected else "MISMATCH"}')
    return wrong

def print_state(label, expected, actual):
    print(f'{label:30s} expected={expected!r} actual={actual!r} {"OK" if actual == expected else "MISMATCH"}')
    return actual != expected

def check_self_test():
    return sum(print_state(label, expected, compare_pages('page', committed, fresh, io.StringIO()))
               for label, committed, fresh, expected in CHECK_STATES)

def render_self_test():
    wrong = 0
    with tempfile.TemporaryDirectory() as cases_dir:
        for label, name, digits, error, info_row, expected in RENDER_STATES:
            os.makedirs(os.path.join(cases_dir, name, 'analysis'))
            open(os.path.join(cases_dir, name, 'analysis', 'report.md'), 'w').write(
                f'- **Verdict**: **PASS**\n{info_row}| y | {error} | 0 | 0 | 0 | 0 | {digits} | 0 |\n')
            row = build_row(name, 'passed', 'Completed', cases_dir)
            wrong += print_state(label, expected, row.split(' | ', 2)[2].rsplit(' | ', 1)[0])
    return wrong

def self_test():
    """Prove the gate, the band comparison and the row rendering on every state they can reach."""
    return 1 if gate_self_test() + check_self_test() + render_self_test() else 0

def main():
    parser = argparse.ArgumentParser()
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--gate', action='store_true')
    mode.add_argument('--check', metavar='PAGE')
    mode.add_argument('--write', metavar='PAGE')
    mode.add_argument('--self-test', action='store_true')
    parser.add_argument('--build-dir', default='validation/build')
    parser.add_argument('--validation-dir', default='validation')
    parser.add_argument('--results')
    args = parser.parse_args()

    if args.self_test:
        return self_test()
    cases_dir = os.path.join(args.validation_dir, 'cases')
    entries = load_entries(args.results or find_results(args.build_dir))
    if args.gate:
        return run_gate(entries, cases_dir)

    path = args.check or args.write
    regenerated = replace_region(open(path).read(), render_region(entries, cases_dir))
    if args.check:
        return check_page(path, regenerated)
    open(path, 'w').write(regenerated)
    return 0

if __name__ == '__main__':
    sys.exit(main())
