"""Run the exact join on census rows, cheapest first.  usage: run_census.py census.jsonl out.jsonl max_log10cost [n]"""
import json, subprocess, sys, os, time
rows = [json.loads(l) for l in open(sys.argv[1])]
maxc = float(sys.argv[3]); only = int(sys.argv[4]) if len(sys.argv) > 4 else None
done = set()
if os.path.exists(sys.argv[2]):
    for l in open(sys.argv[2]):
        d = json.loads(l); done.add(json.dumps([d['n'], d['ms'], d['gens'], d['sums']]))
rows = [r for r in rows if r['log10cost'] <= maxc and (only is None or r['n'] == only)]
rows.sort(key=lambda r: r['log10cost'])
out = open(sys.argv[2], 'a')
for r in rows:
    key = json.dumps([r['n'], r['ms'], r['gens'], r['sums']])
    if key in done: continue
    order = sorted(range(4), key=lambda i: r['lists'][i])
    arr = [order[0], order[3], order[1], order[2]]            # (smallest, largest) x (middle two)
    spec = '%d %s\n%d\n' % (len(r['ms']), ' '.join(map(str, r['ms'])), len(r['gens']))
    spec += ''.join(' '.join(map(str, g)) + '\n' for g in r['gens'])
    spec += ''.join(' '.join(map(str, r['sums'][i])) + '\n' for i in arr)
    path = '/tmp/census_%d.spec' % os.getpid(); open(path, 'w').write(spec)
    t0 = time.time()
    p = subprocess.run([os.path.join(os.path.dirname(os.path.abspath(__file__)), 'engine'), path, '400000000', '1', '4'], capture_output=True, text=True)
    res = [l for l in p.stdout.splitlines() if l.startswith('RESULT')]
    sols = [l.split(' ', 1)[1] for l in p.stdout.splitlines() if l.startswith('SOLUTION')]
    info = p.stderr.splitlines()[0] if p.stderr else ''
    rec = dict(n=r['n'], order=r['order'], ms=r['ms'], gens=r['gens'], U=r['U'], t=r['t'], blocks=r['blocks'], sums=r['sums'],
               log2space=r['log2space'], log10cost=r['log10cost'], info=info, result=res[0] if res else 'FAILED rc=%d' % p.returncode,
               solutions=sols, seconds=round(time.time() - t0, 1))
    out.write(json.dumps(rec) + '\n'); out.flush()
    print(r['n'], r['ms'], 'U', r['U'], 't', r['t'], r['blocks'], 'space 2^%s' % r['log2space'], '|', info, '|', rec['result'], flush=True)
    if sols: print('!!!!!!!! SOLUTION FOUND', r['n'], flush=True)
