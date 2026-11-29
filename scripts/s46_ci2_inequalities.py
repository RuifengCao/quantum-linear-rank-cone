#!/usr/bin/env python3
"""s46: the five-party stabilizer inequalities behind the exclusions with two common informations (R56, R57).

For each certificate of results/2026-11-23_r56-sandbox/certificates_ci2.json and
results/2026-11-24_r57-sandbox/certificates_ci2.json (scripts/s43_certify_ci2.py): the certificate is re-checked
exactly (epr1kit.stabcert.verify_exclusion_ci2: its terms cancel on every set that meets Z1 or Z2 and leave the form
F_S, valid for every stabilizer state of every prime local dimension), and the form is written out in S(X) notation
(F the purifier, S(F) = S(ABCDE)), with the two common informations, its value on the excluded ray, its S6 orbit, and
whether it lies in the S6 orbit of a class of data/s17_ineq_classes.npy, data/s22_ineq_classes.npy or
data/s22_ineq_classes_a2i.npy.  Facet test, as in scripts/s19_facet_check.py: the tight set of the form on two sets of
known realisable vectors, each closed under S6 and joined with the 760 six-qubit graph states of
data/graphstate_vecs.npy, which lie in the stabilizer cone of every local dimension:
  every_d  the orbits known for every local dimension: data/stab5_extreme_reps.npy and the rows every_d.rows of STATUS;
  qubit    all known orbits: data/stab5_extreme_reps.npy and every realisations_*.npz of a results/*-sandbox folder up
           to that of STATUS (their number must match the counts of STATUS).
Rank 30 of the tight vectors (the rank modulo a large prime, a lower bound on the rank over Q; the hyperplane has
dimension 30) certifies a facet: of the qubit cone for the second set, and for the first of the stabilizer cone of
every local dimension for which the form is valid (every prime d by the certificate).  Finally the S6 images of the
form are evaluated on the undecided list of STATUS.

  python3 scripts/s46_ci2_inequalities.py --status results/.../status.json --out ci2.json [--txt ci2.txt]
"""
import argparse, glob, json, os, sys
from fractions import Fraction
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)
from epr1kit import core, stabcert

R = lambda p: os.path.join(REPO, p)
CERTS = ['results/2026-11-23_r56-sandbox/certificates_ci2.json', 'results/2026-11-24_r57-sandbox/certificates_ci2.json']
CLASSES = ['data/s17_ineq_classes.npy', 'data/s22_ineq_classes.npy', 'data/s22_ineq_classes_a2i.npy']
L30 = 'results/2026-10-02_a2-status/undecided_reps.npy'
NAMES = 'ABCDEF'


def setname(m, ext=('Z1', 'Z2')):
    s = ''.join(NAMES[i] for i in range(6) if m >> i & 1)
    return s + ''.join(z for i, z in enumerate(ext) if m >> (6 + i) & 1)


def form_text(F):
    """F . S >= 0 over the 31 nonempty subsets X of ABCDE (index = mask - 1) as 'positive side >= negative side'."""
    side = lambda sg: ' + '.join((f'{abs(c)} ' if abs(c) != 1 else '') + f'S({setname(i + 1)})'
                                 for i, c in enumerate(F) if c * sg > 0)
    return f'{side(1)} >= {side(-1)}'


def key(f, P6):
    f = np.asarray(f, dtype=np.int64)
    g = int(np.gcd.reduce(np.abs(f)))
    return core.class_reps((f // g)[None, :], P6, offset=4096, width='u16')[0][0].hex()


def tight_rank(V, F):
    vals = V @ np.asarray(F, dtype=np.int64)
    z = np.flatnonzero(vals == 0)
    return int(vals.min()), int(z.size), (int(core.rank_mod_p(V[z])) if z.size else 0)


def known_sets(status_path):
    S = json.load(open(R(status_path)))
    folder = os.path.basename(os.path.dirname(status_path))
    U30 = np.load(R(L30)).astype(np.int64)
    base = np.load(R('data/stab5_extreme_reps.npy')).astype(np.int64)
    files = sorted(f for f in glob.glob(R('results/*-sandbox/realisations_*.npz'))
                   if os.path.basename(os.path.dirname(f)) <= folder)
    rows = []
    for f in files:
        rows += [int(x) for x in np.load(f)['row']]
    assert len(rows) == len(set(rows)) == S['known_extreme_ray_orbits'] - base.shape[0] == S['realised_after_submission']
    ev = [int(x) for x in S['every_d']['rows']]
    assert set(ev) <= set(rows) and len(ev) == S['every_d']['unimodular']
    P6 = core.perms31_s6()
    GS = core.load('graphstate_vecs').astype(np.int64)
    clos = lambda E: np.unique(np.vstack([E[:, P6].reshape(-1, 31), GS]), axis=0)
    info = dict(status=status_path, realisations_files=[os.path.relpath(f, REPO) for f in files],
                every_d_orbits=int(base.shape[0] + len(ev)), qubit_orbits=int(base.shape[0] + len(rows)),
                graph_states=int(GS.shape[0]))
    return S, U30, P6, clos(np.vstack([base, U30[ev]])), clos(np.vstack([base, U30[rows]])), info


def build(status_path):
    S, U30, P6, Ved, Vq, info = known_sets(status_path)
    info.update(every_d_vectors=int(Ved.shape[0]), qubit_vectors=int(Vq.shape[0]))
    i30 = {tuple(int(x) for x in v): i for i, v in enumerate(U30)}
    cls = {}
    for path in CLASSES:
        for j, c in enumerate(np.load(R(path)).astype(np.int64)):
            cls.setdefault(key(c, P6), f'{path}[{j}]')
    und = np.array(S['undecided_rows_r30'], dtype=np.int64)
    out = []
    for path in CERTS:
        C = json.load(open(R(path)))
        src = json.load(open(R(C['source'].split()[0])))
        rays = np.load(R(src['rays'])).astype(np.int64)
        for c in C['certificates']:
            r = np.array(c['ray'], dtype=np.int64)
            assert np.array_equal(r, rays[int(c['index'])])
            terms = [(tuple(t[0]), Fraction(t[1])) for t in c['terms']]
            ok, val = stabcert.verify_exclusion_ci2(r, c['P1'], c['P2'], terms, F_S=c['F_S'])
            F = [int(x) for x in c['F_S']]
            imgs = np.unique(np.asarray(F, dtype=np.int64)[P6], axis=0)
            mn_ed, t_ed, rk_ed = tight_rank(Ved, F)
            mn_q, t_q, rk_q = tight_rank(Vq, F)
            cut = sorted(int(x) for x in und[(U30[und] @ imgs.T).min(1) < 0])
            out.append(dict(certificate=path, index=int(c['index']), rays=src['rays'], row30=i30[tuple(int(x) for x in r)],
                            P1=[setname(m) for m in c['P1']], P2=[setname(m) for m in c['P2']], terms=len(c['terms']),
                            verified=bool(ok), F_S=F, inequality=form_text(F),
                            value_on_ray=int(np.dot(F, r)), certificate_value=str(val), orbit_size=int(imgs.shape[0]),
                            same_orbit_as=cls.get(key(F, P6)),
                            every_d=dict(min=mn_ed, tight=t_ed, tight_rank=rk_ed, facet=rk_ed == 30),
                            qubit=dict(min=mn_q, tight=t_q, tight_rank=rk_q, facet=rk_q == 30),
                            cuts_undecided_rows30=cut))
    keys = [key(d['F_S'], P6) for d in out]
    return dict(known=info, forms=len(out), distinct_orbits=len(set(keys)),
                facets_every_d=sum(d['every_d']['facet'] for d in out), facets_qubit=sum(d['qubit']['facet'] for d in out),
                note=('F_S . S >= 0 holds for every stabilizer state of every prime local dimension (exact certificate: '
                      'Shannon inequalities, conditional Ingleton instances and two common informations of the six '
                      'systems); rank of the tight vectors modulo a large prime'), inequalities=out)


def write_txt(D, path):
    L = [f'Five-party stabilizer inequalities from the exclusions with two common informations ({D["forms"]}; '
         f'{D["facets_every_d"]} certified facets for every local dimension).',
         f'Known vectors: {D["known"]["every_d_orbits"]} orbits for every d ({D["known"]["every_d_vectors"]} vectors with '
         f'the {D["known"]["graph_states"]} graph states), {D["known"]["qubit_orbits"]} for qubits '
         f'({D["known"]["qubit_vectors"]} vectors); status {D["known"]["status"]}.', '']
    for k, d in enumerate(D['inequalities'], 1):
        L += [f'({k}) {d["inequality"]}',
              f'    excludes R30 row {d["row30"]} (row {d["index"]} of {d["rays"]}): value {d["value_on_ray"]}; '
              f'Z1 = common information of ({d["P1"][0]}, {d["P1"][1]}), Z2 of ({d["P2"][0]}, {d["P2"][1]}); '
              f'{d["terms"]} terms, verified {d["verified"]}',
              f'    S6 orbit of size {d["orbit_size"]}, same orbit as a class of data/: {d["same_orbit_as"]}; '
              f'tight rank {d["every_d"]["tight_rank"]} (every d), {d["qubit"]["tight_rank"]} (qubits): '
              f'facet {d["every_d"]["facet"]}; cuts undecided rows {d["cuts_undecided_rows30"]}', '']
    open(path, 'w').write('\n'.join(L))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--status', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--txt', default=None)
    a = ap.parse_args()
    D = build(os.path.relpath(os.path.abspath(a.status), REPO))
    json.dump(D, open(a.out, 'w'), indent=1)
    if a.txt:
        write_txt(D, a.txt)
    print(f'{D["forms"]} forms in {D["distinct_orbits"]} S6 orbits; verified {[d["verified"] for d in D["inequalities"]]}; '
          f'facets for every d {D["facets_every_d"]}, for qubits {D["facets_qubit"]}')


if __name__ == '__main__':
    main()
