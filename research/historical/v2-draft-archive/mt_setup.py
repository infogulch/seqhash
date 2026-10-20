"""Mullan-Tsaban attack on seqhash v1, setup and finishing steps (pure Python field ops from v1 seqhash.py).
phase1-setup : choose a 2-byte split word u0, eigenvector e of H(u0), basis P=[e | e2], write conjugated table P^-1 T_b P
phase2-setup : given u1 (word with H(u1) e ~ e), write 256-entry table of products of 8 symbols over {C0,C1}
finish       : expand symbol words to bytes, build X = U||V, Y = V||U, verify H(X)==H(Y) with v1's own hash."""
import sys, os, json, struct
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "../..")))
import seqhash as S
m, inv = S.gf_mul_py, S.gf_inv
def solve_z2z(c):
    """solve z^2+z=c over GF(2^64) by linear algebra over GF(2) (map is F2-linear, kernel {0,1})."""
    cols = [m(1 << j, 1 << j) ^ (1 << j) for j in range(64)]
    # gaussian elimination on augmented system: sum_j z_j*cols[j] = c
