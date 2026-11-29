#!/usr/bin/env python3
"""s45: per-row record of the realisation searches and exclusion tests behind each undecided orbit (R78).

For every laptop job in jobs.json that searched for realisations (s16 graph-state annealing, the a2-long jobs; s41
CSS search and s44 fixed-structure CSS search at lambda = 2) and has its output folder in results/, the rows of the
job's input list are matched to the rows of LIST by the ray vector, and the record of each row gets one entry per job:
job, kind (s16, css, s44), lambda, seconds spent on the row (budget per search times the number of searches, from the
job's command), number of searches, and the best residual the job reports for the row (None if it reports none).
Rows are read from the command: an explicit --rows list, a --rows $(python3 -c ...) expression (evaluated here, as the
job did), or all rows of the input list; the --budget bands of s41 and s44 decide the seconds (N above every band, or
zero copies: no search), and s44 searches only rows with a forced triple (its output lists them).  The two
exclusion tests run on the whole lists, E2 at maxsize 2 with nested pairs (ci2-ingleton, ci2-ingleton2) and E2 at
maxsize 3 without (ci3), add their verdict per row.  Every row of LIST also passed the single-common-information
tests of R28-R30 (that is what undecided means), which are not repeated per row.

Not covered: searches outside these laptop jobs (the server and sandbox searches before 2026-11-17, sandbox searches
of later rounds), so the seconds are a lower bound on the effort spent on a row.

  python3 scripts/s45_row_history.py LIST.npy --out row_history.json [--csv row_history.csv]
"""
import argparse, collections, json, os, re, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
R = lambda p: os.path.join(REPO, p)
L30 = 'results/2026-10-02_a2-status/undecided_reps.npy'
key = lambda v: tuple(int(x) for x in v)
Nof = lambda v: int(v[0] + v[1] + v[3] + v[7] + v[15] + v[30])      # h(A..F) = qubits at lambda = 1
E2 = [('ci2_maxsize2_nested', 'results/2026-11-24_ci2-ingleton2/ci2_ingleton2.json'),
      ('ci3_maxsize3', 'results/2026-11-28_ci3/ci3.json')]


def parse_budget(spec):
    out = []
    for part in spec.split(','):
        nmax, rest = part.split(':')
        sec, _, cop = rest.partition('x')
        out.append((int(nmax), float(sec), int(cop) if cop else 1))
    return sorted(out)


def job_rows(cmd, U):
    m = re.search(r'--rows \$\(python3 -c "(.*?)"\)', cmd)
    if m:
        p = subprocess.run([sys.executable, '-c', m.group(1)], cwd=REPO, capture_output=True, text=True, check=True)
        return [int(x) for x in p.stdout.strip().split(',')]
    m = re.search(r'--rows (\d[\d,]*)', cmd)
    if m:
        return [int(x) for x in m.group(1).split(',')]
    return list(range(len(U)))


SINCE = '2026-11-17'                                                  # a2-long, the first job after submission


def folder_of(job):
    f = sorted(d for d in os.listdir(R('results')) if re.fullmatch(r'\d{4}-\d{2}-\d{2}_' + re.escape(job), d))
    return ('results/' + f[-1]) if f and f[-1][:10] >= SINCE else None


def collect():
    """(job, kind, lam, input list, output json, {input row: (seconds, searches)}) for every realisation search."""
    J = json.load(open(R('jobs.json')))['jobs']
    runs = []
    for job, e in J.items():
        cmd, fd = e['cmd'], folder_of(job)
        if fd is None:
            continue
        for m in re.finditer(r'scripts/s16_stab_search\.py (\S+) --lams (\d+) --seconds (\d+) .*?--out (\S+)\.npz', cmd):
            inp, lam, sec, out = fd + '/' + m.group(1), int(m.group(2)), float(m.group(3)), fd + '/' + m.group(4) + '.npz.json'
            U = np.load(R(inp)).astype(np.int64)
            runs.append(dict(job=job, kind='s16', lam=lam, input=inp, json=out, plan={k: (sec, 1) for k in range(len(U))}))
        m = re.search(r'scripts/(s41_css_search|s44_fixed_search)\.py (results/\S+\.npy) (.*?)--out (\S+)\.npz', cmd)
        if m and '--check' not in m.group(3):
            kind = 'css' if m.group(1) == 's41_css_search' else 's44'
            inp, out = m.group(2), fd + '/' + m.group(4) + '.npz.json'
            U = np.load(R(inp)).astype(np.int64)
            bands = parse_budget(re.search(r'--budget (\S+)', cmd).group(1))
            d = json.load(open(R(out)))
            plan = {}
            for k in job_rows(cmd, U):
                if kind == 's44' and str(k) not in d['triples']:
                    continue
                band = next((b for b in bands if Nof(U[k]) <= b[0]), None)
                if band is not None and band[2] > 0:
                    plan[k] = (band[1] * band[2], band[2])
            runs.append(dict(job=job, kind=kind, lam=2, input=inp, json=out, plan=plan))
    return runs


def build(listpath):
    L = np.load(R(listpath)).astype(np.int64)
    idx = {key(v): i for i, v in enumerate(L)}
    U30 = np.load(R(L30)).astype(np.int64)
    i30 = {key(v): i for i, v in enumerate(U30)}
    rec = [dict(index=i, row30=i30[key(v)], N=Nof(v), triple=False, searches=[], e2={}) for i, v in enumerate(L)]
    runs, jobs = collect(), []
    for r in runs:
        U = np.load(R(r['input'])).astype(np.int64)
        d = json.load(open(R(r['json'])))
        br = {int(k.split(':')[0]): v for k, v in d['best_residual'].items() if int(k.split(':')[1]) == r['lam']}
        n = 0
        for k, (sec, cnt) in sorted(r['plan'].items()):
            i = idx.get(key(U[k]))
            if i is None:
                continue
            rec[i]['searches'].append([r['job'], r['kind'], r['lam'], sec, cnt, br.get(k)])
            n += 1
        if r['kind'] == 's44':
            for k in d['triples']:
                i = idx.get(key(U[int(k)]))
                if i is not None:
                    rec[i]['triple'] = True
        jobs.append(dict(job=r['job'], kind=r['kind'], lam=r['lam'], input=r['input'], output=r['json'], rows_of_list=n))
    for name, path in E2:
        d = json.load(open(R(path)))
        U = np.load(R(d['rays'])).astype(np.int64)
        for k, e in d['results'].items():
            i = idx.get(key(U[int(k)]))
            if i is not None:
                rec[i]['e2'][name] = dict(combos=e['combos'], done=e['done'], trouble=e['trouble'],
                                          verdict='feasible' if e['infeasible'] is None else 'infeasible')
    for x in rec:
        x['searches'].sort(key=lambda s: (s[0], s[2]))
        groups = [('css', lambda s: s[1] in ('css', 's44'))] + \
            [(f'anneal_l{lam}', lambda s, lam=lam: s[1] == 's16' and s[2] == lam) for lam in (1, 2, 3)]
        for name, sel in groups:
            ss = [s for s in x['searches'] if sel(s)]
            x[f'{name}_seconds'] = sum(s[3] for s in ss)
            res = [s[5] for s in ss if s[5] is not None]
            x[f'{name}_best'] = min(res) if res else None
    band = lambda N: '<=21' if N <= 21 else '22-32' if N <= 32 else '33-40' if N <= 40 else '41-64'
    summ = collections.OrderedDict()
    for b in ('<=21', '22-32', '33-40', '41-64'):
        xs = [x for x in rec if band(x['N']) == b]
        if not xs:
            continue
        h2 = sorted(x['css_seconds'] / 3600 for x in xs)
        b2 = collections.Counter(min(x['css_best'], 10) if x['css_best'] is not None else None for x in xs)
        summ[b] = dict(rows=len(xs), triple=sum(x['triple'] for x in xs),
                       css_hours_median=round(float(np.median(h2)), 3), css_hours_max=round(max(h2), 3),
                       css_best_residual={str(k): v for k, v in sorted(b2.items(), key=lambda t: (t[0] is None, t[0] or 0))},
                       anneal_l1_hours_median=round(float(np.median([x['anneal_l1_seconds'] / 3600 for x in xs])), 3),
                       ci2_feasible=sum(x['e2'].get('ci2_maxsize2_nested', {}).get('verdict') == 'feasible' for x in xs),
                       ci3_feasible=sum(x['e2'].get('ci3_maxsize3', {}).get('verdict') == 'feasible' for x in xs))
    head = dict(list=listpath, rows=len(rec), jobs=sorted(jobs, key=lambda j: (j['job'], j['lam'])), e2=[p for _, p in E2],
                fields=('index (row of list), row30 (row of the R30 list), N (qubits at lambda = 1), triple (forced triple, '
                        's44), searches: [job, kind, lambda, seconds on the row, searches, best residual], css_seconds '
                        'and css_best (CSS searches at lambda = 2, s41 and s44; residual: the sum over the 63 unions of '
                        'column groups of |rank - h|), anneal_lL_seconds and anneal_lL_best (graph-state annealing, s16, '
                        'at lambda = L; residual: the sum over the cuts of |cut rank - target|), e2: verdicts of E2 at '
                        'maxsize 2 with nested pairs and at maxsize 3'),
                note=('laptop jobs since a2-long only (2026-11-17 on); earlier server and sandbox searches are not '
                      'included, so the seconds are a lower bound.  Every row passed the single-common-information tests '
                      'of R28-R30'),
                summary_by_N=summ)
    return head, rec


def write(head, rec, out, csv=None):
    body = json.dumps(head, indent=1)[:-2]
    lines = ',\n'.join('  ' + json.dumps(x, separators=(',', ':')) for x in rec)
    open(out, 'w').write(body + ',\n "records": [\n' + lines + '\n ]\n}\n')
    if csv:
        cols = ['index', 'row30', 'N', 'triple', 'css_seconds', 'css_best', 'anneal_l1_seconds', 'anneal_l1_best',
                'anneal_l2_seconds', 'anneal_l2_best', 'anneal_l3_seconds', 'anneal_l3_best', 'searches',
                'ci2_maxsize2_nested', 'ci3_maxsize3']
        with open(csv, 'w') as f:
            f.write(','.join(cols) + '\n')
            for x in rec:
                v = [x['index'], x['row30'], x['N'], int(x['triple']), int(x['css_seconds']), x['css_best']]
                for lam in (1, 2, 3):
                    v += [int(x[f'anneal_l{lam}_seconds']), x[f'anneal_l{lam}_best']]
                v += [len(x['searches']), x['e2'].get('ci2_maxsize2_nested', {}).get('verdict', ''),
                      x['e2'].get('ci3_maxsize3', {}).get('verdict', '')]
                f.write(','.join('' if t is None else str(t) for t in v) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('list')
    ap.add_argument('--out', required=True)
    ap.add_argument('--csv', default=None)
    a = ap.parse_args()
    head, rec = build(os.path.relpath(os.path.abspath(a.list), REPO))
    write(head, rec, a.out, a.csv)
    print(f'{len(rec)} rows; {len(head["jobs"])} search runs from jobs.json; written {a.out}' + (f' and {a.csv}' if a.csv else ''))
    for b, s in head['summary_by_N'].items():
        print(f'  N {b}: {s}')


if __name__ == '__main__':
    main()
