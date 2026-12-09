# Source: Grok verification supplied by repository owner, 2026-12-07.
# Python body preserved from the supplied shell heredoc.
import numpy as np

def check(n):
    d = 1 << n
    # basis of shell: index a=0..d-1
    # P_C |a,s> = chi(a) * 2^{-n/2} |a>
    # v_s(a) = chi(a) * 2^{-n/2}
    B = np.ones(d) / np.sqrt(d)
    images_bright = []
    ranks = []
    for mask in range(d):
        # s_j = -1 if bit j of mask set, else +1. chi(a)= (-1)^{popcount(a & mask)}
        chi = np.array([1 if bin(a & mask).count('1') % 2 == 0 else -1 for a in range(d)], float)
        v = chi / np.sqrt(d)
        # image of v
        img = chi * v / np.sqrt(d)   # component along |a>
        images_bright.append(img)
        # map matrix L_aa' = delta * chi(a)/sqrt(d)
        # image of v^perp: since L = d^{-1/2} U, U=diag(chi), image should be span of all but B
        # take an ONB of v^perp and map
        # Householder-like: complete basis
        A = np.eye(d) - np.outer(v, v)
        # columns of A span v^perp but not independent; use svd
        u, s, vt = np.linalg.svd(A)
        dark_basis = u[:, :d-1]  # if singular values of projector are 1 (d-1 times)
        # numerical: columns with singular value ~1
        dark_basis = u[:, s > 0.5]
        mapped = (chi[:, None] * dark_basis) / np.sqrt(d)
        # project mapped onto B and onto orthogonal
        coef_B = B @ mapped
        # rank of mapped relative to full D_C = B^perp
        # remove B component and see span dim
        M = mapped - np.outer(B, B @ mapped)
        r = np.linalg.matrix_rank(M, tol=1e-8)
        ranks.append((mask, r, np.max(np.abs(coef_B)), np.linalg.norm(img - B/np.sqrt(d))))
    imgs = np.stack(images_bright)
    # all images equal?
    spread = np.max(np.abs(imgs - imgs[0]))
    print(f'n={n} bright images identical to 2^{{-n/2}}|B|: spread={spread:.2e}')
    print(f'   dark-image dims (expect {d-1}):', sorted(set(r for _, r, _, _ in ranks)))
    print(f'   max |<B|mapped dark>|:', max(cb for _, _, cb, _ in ranks))
    print(f'   ||img - B/sqrt(d)|| max:', max(e for *_, e in ranks))

for n in (1, 2, 3):
    check(n)
