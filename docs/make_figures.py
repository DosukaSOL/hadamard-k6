"""Regenerate the README figures from the repository's own data.  Run from the repository root."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.colors import ListedColormap
from PIL import Image

sys.path.insert(0, 'verify')
from theorem7 import assemble, is_hadamard

OUT = 'docs/img'
INK, PAPER = '#1f2a44', '#f6f4ee'
TEXT, TEXT2, GRID = '#191919', '#666666', '#e6e6e6'
BLUE, ORANGE, GRAY = '#257de0', '#f47230', '#c9c9c9'
if any('Inter' in f.name for f in font_manager.fontManager.ttflist):
    plt.rcParams['font.family'] = 'Inter'
plt.rcParams.update({'text.color': TEXT, 'axes.labelcolor': TEXT2, 'xtick.color': TEXT2, 'ytick.color': TEXT2})


def rgb(h): return tuple(int(h[i:i+2], 16) for i in (1, 3, 5))


def banner():
    """Strip of the order-2396 matrix (Hanson 2026), rebuilt and verified by verify/theorem7.py."""
    d = json.load(open('data/hanson_2396_certificate.json'))
    H = assemble(dict(dims=d['dims'], coset=d['coset_ids'], X=d['X'], Y=d['Y'], Z=d['Z'], W=d['W'], K=d['K'], E=d['E']))
    assert is_hadamard(H)
    crop = H[:300, :1200]
    img = np.where(crop[..., None] > 0, np.array(rgb(INK), dtype=np.uint8), np.array(rgb(PAPER), dtype=np.uint8))
    Image.fromarray(img.astype(np.uint8)).save(f'{OUT}/banner_2396.png')


def anatomy():
    """The order-140 matrix built end to end by this repository, with its parts labelled."""
    rows = [l.strip() for l in open('results/H140.txt')]
    H = np.array([[1 if c == '+' else -1 for c in r] for r in rows])
    n, b, v = 140, 20, 30
    fig, ax = plt.subplots(figsize=(7.4, 7.4), dpi=150)
    ax.imshow(H, cmap=ListedColormap([PAPER, INK]), interpolation='nearest', extent=(0, n, n, 0))
    for k in range(5):
        p = b + k * v
        ax.plot([p, p], [0, n], color=ORANGE, lw=1.4)
        ax.plot([0, n], [p, p], color=ORANGE, lw=1.4)
    box = dict(boxstyle='round,pad=0.35', fc='white', ec='none', alpha=0.93)
    ax.text(b / 2, b / 2, 'K', ha='center', va='center', fontsize=13, fontweight='bold', bbox=box)
    ax.text(b + 2 * v, b / 2, 'E  (border rows, constant on cosets)', ha='center', va='center', fontsize=11, fontweight='bold', bbox=box)
    ax.text(b / 2, b + 2 * v, 'F  (border columns)', ha='center', va='center', fontsize=11, fontweight='bold', rotation=90, bbox=box)
    T = '$^{T}$'
    names = [['A', 'BR', 'CR', 'DR'], ['−BR', 'A', f'D{T}R', f'−C{T}R'], ['−CR', f'−D{T}R', 'A', f'B{T}R'], ['−DR', f'C{T}R', f'−B{T}R', 'A']]
    for i in range(4):
        for j in range(4):
            ax.text(b + j * v + v / 2, b + i * v + v / 2, names[i][j], ha='center', va='center', fontsize=10.5, bbox=box)
    ax.set_xticks([0, 20, 50, 80, 110, 140]); ax.set_yticks([0, 20, 50, 80, 110, 140])
    ax.tick_params(length=0, labelsize=9)
    for s in ax.spines.values(): s.set_visible(False)
    ax.set_title('Anatomy of a bordered Goethals–Seidel matrix (order 140, built by this repository)', fontsize=11.5, loc='left', pad=12, fontweight='bold')
    fig.text(0.125, 0.045, '20-row border  +  4 × 4 array of group-developed blocks on a group of order 30.   Dark = +1, light = −1.', fontsize=9, color=TEXT2)
    fig.subplots_adjust(left=0.07, right=0.98, top=0.93, bottom=0.09)
    fig.savefig(f'{OUT}/anatomy_h140.png', facecolor='white'); plt.close(fig)


def census():
    """Candidate (structure, pattern) pairs by join cost, split by what was done with them."""
    rows = [json.loads(l) for l in open('results/census_t12.jsonl')]
    key = lambda r: json.dumps([r['n'], r['ms'], r['gens'], r['sums']])
    ran = {key(json.loads(l)) for l in open('results/runs.jsonl')}
    est = {key(json.loads(l)) for l in open('results/estimates.jsonl')}
    ks = list(range(3, 28)); cnt = {s: [0] * len(ks) for s in ('searched', 'estimated', 'rest')}
    for r in rows:
        k = int(r['log10cost']); s = 'searched' if key(r) in ran else 'estimated' if key(r) in est else 'rest'
        cnt[s][ks.index(k)] += 1
    fig, ax = plt.subplots(figsize=(9.2, 4.3), dpi=150)
    bottom = np.zeros(len(ks))
    labels = {'searched': f"searched exhaustively, all empty ({sum(cnt['searched']):,})",
              'estimated': f"scored by the estimator only ({sum(cnt['estimated']):,})",
              'rest': f"not examined ({sum(cnt['rest']):,})"}
    for s, col in (('searched', BLUE), ('estimated', ORANGE), ('rest', GRAY)):
        ax.bar(ks, cnt[s], bottom=bottom, width=0.62, color=col, edgecolor='white', linewidth=1.2, label=labels[s], zorder=3)
        bottom += np.array(cnt[s])
    for x, tot in zip(ks, bottom):
        if tot: ax.text(x, tot + 22, f'{int(tot):,}', ha='center', va='bottom', fontsize=8, color=TEXT2)
    ax.set_xticks(ks[::2]); ax.set_xticklabels([f'10$^{{{k}}}$' for k in ks[::2]], fontsize=9)
    ax.set_xlabel('cost of the exact join (pair operations)', fontsize=9.5)
    ax.set_ylabel('candidate (structure, pattern) pairs', fontsize=9.5)
    ax.yaxis.grid(True, color=GRID, lw=0.8, zorder=0); ax.set_axisbelow(True)
    for s in ('top', 'right', 'left'): ax.spines[s].set_visible(False)
    ax.spines['bottom'].set_color('#bdbdbd'); ax.tick_params(length=0)
    ax.set_ylim(0, max(bottom) * 1.13)
    ax.legend(frameon=False, fontsize=9, loc='upper right')
    ax.set_title(f'Census: {len(rows):,} candidates across 20 open orders, by search cost', fontsize=11.5, loc='left', pad=12, fontweight='bold')
    fig.tight_layout(); fig.savefig(f'{OUT}/census_cost.png', facecolor='white'); plt.close(fig)


def pipeline():
    steps = [('1', 'Structure', 'group G, subgroup of', 'index 6, symmetry U'), ('2', 'Coset sums', 'patterns allowed by', 'the border and Σr² = 4n'),
             ('3', 'Lists', 'all orbit-sign vectors', 'with those coset sums'), ('4', 'Exact join', '64-bit hashes of the', 'autocorrelation vectors'),
             ('5', 'Verify', 'exact arithmetic, then', 'H Hᵀ = nI on the matrix')]
    W, Hh, bw, bh, gap, x0, y0 = 1000, 190, 168, 112, 32, 24, 52
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {Hh}" width="{W}" height="{Hh}" font-family="Inter, -apple-system, Segoe UI, Helvetica, Arial, sans-serif">',
         f'<rect width="{W}" height="{Hh}" rx="14" fill="#ffffff"/>',
         '<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto"><path d="M0,0 L10,5 L0,10 z" fill="#8a8a8a"/></marker></defs>',
         f'<text x="{x0}" y="30" font-size="15" font-weight="700" fill="{TEXT}">Search pipeline</text>']
    for i, (num, title, l1, l2) in enumerate(steps):
        x = x0 + i * (bw + gap)
        s.append(f'<rect x="{x}" y="{y0}" width="{bw}" height="{bh}" rx="10" fill="#f6f8fb" stroke="#d5dbe5"/>')
        s.append(f'<circle cx="{x + 22}" cy="{y0 + 24}" r="12" fill="{BLUE}"/><text x="{x + 22}" y="{y0 + 29}" font-size="13" font-weight="700" fill="#ffffff" text-anchor="middle">{num}</text>')
        s.append(f'<text x="{x + 42}" y="{y0 + 29}" font-size="14.5" font-weight="700" fill="{TEXT}">{title}</text>')
        s.append(f'<text x="{x + 12}" y="{y0 + 62}" font-size="11.5" fill="{TEXT2}">{l1}</text><text x="{x + 12}" y="{y0 + 80}" font-size="11.5" fill="{TEXT2}">{l2}</text>')
        if i < 4: s.append(f'<line x1="{x + bw + 4}" y1="{y0 + bh / 2}" x2="{x + bw + gap - 4}" y2="{y0 + bh / 2}" stroke="#8a8a8a" stroke-width="1.6" marker-end="url(#a)"/>')
    s.append('</svg>')
    open(f'{OUT}/pipeline.svg', 'w').write('\n'.join(s))


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    banner(); anatomy(); census(); pipeline()
    print('figures written to', OUT)
