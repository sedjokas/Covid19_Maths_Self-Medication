"""Complete sim_global.py: run the parameter sets that did not finish there (listed in
sim_global_missing.txt) one per process with a
wall-clock limit, then merge all results into sim_global_results.json."""
import json, re, sys
from multiprocessing import Process, Queue
import sim_global as sg

def worker(k, q):
    q.put(sg.one(k))

if __name__ == '__main__':
    miss = [int(x) for x in open('sim_global_missing.txt').read().split()]
    LIMIT = float(sys.argv[1]) if len(sys.argv) > 1 else 1800
    extra = []
    procs = []
    for k in miss:
        q = Queue(); p = Process(target=worker, args=(k, q)); p.start(); procs.append((k, p, q))
    for k, p, q in procs:
        p.join(LIMIT)
        if p.is_alive():
            p.terminate(); extra.append(dict(k=k, status='timeout'))
            print(k, 'TIMEOUT', flush=True)
        elif p.exitcode != 0:
            extra.append(dict(k=k, status=f'crashed (exit {p.exitcode})')); print(k, 'CRASHED', p.exitcode, flush=True)
        else:
            r = q.get(); r['k'] = k; r['status'] = 'ok'; extra.append(r)
    runs = []
    for line in open('sim_global.log'):
        m = re.match(r'(\d+) R0=([\d.]+) mu1=([\de.+-]+) max rel err ([\de.+-]+)', line)
        if m and int(m.group(1)) not in miss:
            e = float(m.group(4)); runs.append(dict(k=int(m.group(1)), R0=float(m.group(2)), mu1=float(m.group(3)),
                                                   max_rel_err=e, success=e < 1e-3, status='ok'))
    runs += extra
    ok = [r for r in runs if r.get('status') == 'ok']
    n_conv = sum(r['success'] for r in ok)
    worst = max(r['max_rel_err'] for r in ok)
    summ = dict(n_sets=len(runs), n_completed=len(ok), n_converged=n_conv, worst_rel_err=worst,
                not_completed=[r for r in runs if r.get('status') != 'ok'], runs=sorted(runs, key=lambda r: r['k']))
    json.dump(summ, open('sim_global_results.json', 'w'), indent=1)
    print(f"SUMMARY: {n_conv}/{len(ok)} completed sets converged (worst {worst:.2e}); not completed: {len(runs)-len(ok)}")
