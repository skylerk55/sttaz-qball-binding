"""Phase B2nbopt — OPTIMIZED Numba BSSN evolution, physics IDENTICAL to
phaseB2_bssn.py (same equations, gauge 1+log + Gamma-driver eta=1.5,
KO eps=0.2; boundaries handled by the numpy driver code). Only the
execution changes: a stencil kernel for derivatives, a pointwise
kernel for the RHS algebra.

State layout (stack axis 0, 28 fields):
0 chi, 1-6 gt, 7 K, 8-13 At, 14-16 Gam, 17 alpha, 18-20 beta,
21-23 B, 24-25 phi, 26-27 Pi.
Derivative scratch D (51 fields): 0-2 dchi, 3-20 dgt (k*3+ax),
21-23 dalpha, 24-32 dbeta (i*3+ax), 33-35 dK, 36-41 dphi (a*3+ax),
42-50 dGam (k*3+ax).
"""
import numpy as np
from numba import njit, prange

PAIRS = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))


@njit(inline='always')
def pair_idx(i, j):
    if i > j:
        i, j = j, i
    if i == 0:
        return j
    if i == 1:
        return 3 + (j - 1)
    return 5


@njit(inline='always')
def dval(A, i, j, k, axis, dx, n, periodic):
    # First derivative matching phaseB2_bssn.d(): 4th-order centred
    # interior, central at 1/n-2, 3-point one-sided at faces; periodic
    # wraps everywhere.
    if axis == 0:
        if periodic:
            return (-A[(i + 2) % n, j, k] + 8.0 * A[(i + 1) % n, j, k]
                    - 8.0 * A[(i - 1) % n, j, k] + A[(i - 2) % n, j, k]) / (12.0 * dx)
        if 2 <= i <= n - 3:
            return (-A[i + 2, j, k] + 8.0 * A[i + 1, j, k]
                    - 8.0 * A[i - 1, j, k] + A[i - 2, j, k]) / (12.0 * dx)
        if i == 1:
            return (A[2, j, k] - A[0, j, k]) / (2.0 * dx)
        if i == n - 2:
            return (A[n - 1, j, k] - A[n - 3, j, k]) / (2.0 * dx)
        if i == 0:
            return (-3.0 * A[0, j, k] + 4.0 * A[1, j, k] - A[2, j, k]) / (2.0 * dx)
        return (3.0 * A[n - 1, j, k] - 4.0 * A[n - 2, j, k] + A[n - 3, j, k]) / (2.0 * dx)
    if axis == 1:
        if periodic:
            return (-A[i, (j + 2) % n, k] + 8.0 * A[i, (j + 1) % n, k]
                    - 8.0 * A[i, (j - 1) % n, k] + A[i, (j - 2) % n, k]) / (12.0 * dx)
        if 2 <= j <= n - 3:
            return (-A[i, j + 2, k] + 8.0 * A[i, j + 1, k]
                    - 8.0 * A[i, j - 1, k] + A[i, j - 2, k]) / (12.0 * dx)
        if j == 1:
            return (A[i, 2, k] - A[i, 0, k]) / (2.0 * dx)
        if j == n - 2:
            return (A[i, n - 1, k] - A[i, n - 3, k]) / (2.0 * dx)
        if j == 0:
            return (-3.0 * A[i, 0, k] + 4.0 * A[i, 1, k] - A[i, 2, k]) / (2.0 * dx)
        return (3.0 * A[i, n - 1, k] - 4.0 * A[i, n - 2, k] + A[i, n - 3, k]) / (2.0 * dx)
    if periodic:
        return (-A[i, j, (k + 2) % n] + 8.0 * A[i, j, (k + 1) % n]
                - 8.0 * A[i, j, (k - 1) % n] + A[i, j, (k - 2) % n]) / (12.0 * dx)
    if 2 <= k <= n - 3:
        return (-A[i, j, k + 2] + 8.0 * A[i, j, k + 1]
                - 8.0 * A[i, j, k - 1] + A[i, j, k - 2]) / (12.0 * dx)
    if k == 1:
        return (A[i, j, 2] - A[i, j, 0]) / (2.0 * dx)
    if k == n - 2:
        return (A[i, j, n - 1] - A[i, j, n - 3]) / (2.0 * dx)
    if k == 0:
        return (-3.0 * A[i, j, 0] + 4.0 * A[i, j, 1] - A[i, j, 2]) / (2.0 * dx)
    return (3.0 * A[i, j, n - 1] - 4.0 * A[i, j, n - 2] + A[i, j, n - 3]) / (2.0 * dx)


@njit(parallel=True, cache=True)
def derivs_kernel(S, D, dx, periodic):
    n = S.shape[1]
    for i in prange(n):
        for j in range(n):
            for k in range(n):
                for ax in range(3):
                    D[ax, i, j, k] = dval(S[0], i, j, k, ax, dx, n, periodic)
                    D[21 + ax, i, j, k] = dval(S[17], i, j, k, ax, dx, n, periodic)
                    D[33 + ax, i, j, k] = dval(S[7], i, j, k, ax, dx, n, periodic)
                for f in range(6):
                    for ax in range(3):
                        D[3 + f * 3 + ax, i, j, k] = dval(S[1 + f], i, j, k, ax, dx, n, periodic)
                for f in range(3):
                    for ax in range(3):
                        D[24 + f * 3 + ax, i, j, k] = dval(S[18 + f], i, j, k, ax, dx, n, periodic)
                        D[42 + f * 3 + ax, i, j, k] = dval(S[14 + f], i, j, k, ax, dx, n, periodic)
                for a in range(2):
                    for ax in range(3):
                        D[36 + a * 3 + ax, i, j, k] = dval(S[24 + a], i, j, k, ax, dx, n, periodic)


@njit(parallel=True, cache=True)
def physics_kernel(S, D, D1b, D2, R, dx, G, gauge_flag, eta, freeze_flag, periodic):
    n = S.shape[1]
    for i in prange(n):
        for j in range(n):
            for k in range(n):
                chi = S[0, i, j, k]
                gt = np.empty(6)
                for f in range(6):
                    gt[f] = S[1 + f, i, j, k]
                K = S[7, i, j, k]
                At = np.empty(6)
                for f in range(6):
                    At[f] = S[8 + f, i, j, k]
                Gam = np.empty(3)
                for f in range(3):
                    Gam[f] = S[14 + f, i, j, k]
                alpha = S[17, i, j, k]
                beta = np.empty(3)
                B = np.empty(3)
                for f in range(3):
                    beta[f] = S[18 + f, i, j, k]
                    B[f] = S[21 + f, i, j, k]
                phi = np.empty(2)
                Pi = np.empty(2)
                for a in range(2):
                    phi[a] = S[24 + a, i, j, k]
                    Pi[a] = S[26 + a, i, j, k]
                gxx, gxy, gxz, gyy, gyz, gzz = gt[0], gt[1], gt[2], gt[3], gt[4], gt[5]
                det = (gxx * (gyy * gzz - gyz * gyz) - gxy * (gxy * gzz - gyz * gxz)
                       + gxz * (gxy * gyz - gyy * gxz))
                if det < 0.0:
                    det = -det
                if det < 1e-14:
                    det = 1e-14
                ginv = np.empty(6)
                ginv[0] = (gyy * gzz - gyz * gyz) / det
                ginv[1] = (gxz * gyz - gxy * gzz) / det
                ginv[2] = (gxy * gyz - gyy * gxz) / det
                ginv[3] = (gxx * gzz - gxz * gxz) / det
                ginv[4] = (gxy * gxz - gxx * gyz) / det
                ginv[5] = (gxx * gyy - gxy * gxy) / det
                gphys_inv = np.empty(6)
                gphys = np.empty(6)
                for f in range(6):
                    gphys_inv[f] = chi * ginv[f]
                    gphys[f] = gt[f] / chi
                Phi = np.empty((2, 3))
                for a in range(2):
                    for ax in range(3):
                        Phi[a, ax] = D[36 + a * 3 + ax, i, j, k]
                Pi2 = Pi[0] * Pi[0] + Pi[1] * Pi[1]
                s = phi[0] * phi[0] + phi[1] * phi[1]
                V = s - s * s + 0.5 * s * s * s
                grad2 = 0.0
                for a in range(2):
                    for ii in range(3):
                        for jj in range(3):
                            grad2 += gphys_inv[pair_idx(ii, jj)] * Phi[a, ii] * Phi[a, jj]
                rho = Pi2 + grad2 + V
                Si = np.empty(3)
                for ii in range(3):
                    Si[ii] = -(Pi[0] * Phi[0, ii] + Pi[1] * Phi[1, ii])
                Sij = np.empty(6)
                for f in range(6):
                    ii, jj = PAIRS[f]
                    Sij[f] = 2.0 * (Phi[0, ii] * Phi[0, jj] + Phi[1, ii] * Phi[1, jj]) \
                        + gphys[f] * (Pi2 - V - grad2)
                Str = 0.0
                for ii in range(3):
                    for jj in range(3):
                        Str += gphys_inv[pair_idx(ii, jj)] * Sij[pair_idx(ii, jj)]
                dchi = np.empty(3)
                dalpha = np.empty(3)
                dK = np.empty(3)
                for ax in range(3):
                    dchi[ax] = D[ax, i, j, k]
                    dalpha[ax] = D[21 + ax, i, j, k]
                    dK[ax] = D[33 + ax, i, j, k]
                GamT = np.empty((3, 3, 3))
                for kk in range(3):
                    for ii in range(3):
                        for jj in range(3):
                            acc = 0.0
                            for l in range(3):
                                acc += ginv[pair_idx(kk, l)] * (
                                    D[3 + pair_idx(jj, l) * 3 + ii, i, j, k]
                                    + D[3 + pair_idx(ii, l) * 3 + jj, i, j, k]
                                    - D[3 + pair_idx(ii, jj) * 3 + l, i, j, k])
                            GamT[kk, ii, jj] = 0.5 * acc
                Gam1 = np.empty((3, 3, 3))
                for kk in range(3):
                    for ii in range(3):
                        for jj in range(3):
                            acc = 0.0
                            for nn in range(3):
                                acc += gt[pair_idx(kk, nn)] * GamT[nn, ii, jj]
                            Gam1[kk, ii, jj] = acc
                dGam = np.empty((3, 3))
                for kk in range(3):
                    for ax in range(3):
                        dGam[kk, ax] = D[42 + kk * 3 + ax, i, j, k]
                Rt = np.empty(6)
                for f in range(6):
                    ii, jj = PAIRS[f]
                    term = 0.0
                    for l in range(3):
                        for m in range(3):
                            term -= 0.5 * ginv[pair_idx(l, m)] * D2[f * 9 + l * 3 + m, i, j, k]
                    for kk in range(3):
                        term += 0.5 * (gt[pair_idx(kk, ii)] * dGam[kk, jj]
                                       + gt[pair_idx(kk, jj)] * dGam[kk, ii])
                        term += Gam[kk] * Gam1[ii, kk, jj]
                    for l in range(3):
                        for m in range(3):
                            gl = ginv[pair_idx(l, m)]
                            for kk in range(3):
                                term += gl * (GamT[kk, l, ii] * Gam1[jj, kk, m]
                                              + GamT[kk, l, jj] * Gam1[ii, kk, m]
                                              + GamT[kk, ii, m] * Gam1[kk, l, jj])
                    Rt[f] = term
                # chi Ricci part
                DtDt = np.empty((3, 3))
                for ii in range(3):
                    for jj in range(3):
                        v = D2[54 + ii * 3 + jj, i, j, k]
                        for kk in range(3):
                            v -= GamT[kk, ii, jj] * dchi[kk]
                        DtDt[ii, jj] = v
                Lap_chi = 0.0
                for kk in range(3):
                    for l in range(3):
                        Lap_chi += ginv[pair_idx(kk, l)] * DtDt[kk, l]
                gradchi2 = 0.0
                for m in range(3):
                    for nn in range(3):
                        gradchi2 += ginv[pair_idx(m, nn)] * dchi[m] * dchi[nn]
                Rij = np.empty(6)
                for f in range(6):
                    ii, jj = PAIRS[f]
                    Rchi = (0.5 / chi) * (DtDt[ii, jj] + gt[f] * Lap_chi) \
                        - (0.25 / (chi * chi)) * (dchi[ii] * dchi[jj] + 3.0 * gt[f] * gradchi2)
                    Rij[f] = Rt[f] + Rchi
                dlnchi = np.empty(3)
                for ax in range(3):
                    dlnchi[ax] = dchi[ax] / chi
                GamP = np.empty((3, 3, 3))
                for kk in range(3):
                    for ii in range(3):
                        for jj in range(3):
                            corr = 0.5 * ((1.0 if kk == ii else 0.0) * dlnchi[jj]
                                          + (1.0 if kk == jj else 0.0) * dlnchi[ii]
                                          - gt[pair_idx(ii, jj)] * (
                                              ginv[pair_idx(kk, 0)] * dlnchi[0]
                                              + ginv[pair_idx(kk, 1)] * dlnchi[1]
                                              + ginv[pair_idx(kk, 2)] * dlnchi[2]))
                            GamP[kk, ii, jj] = GamT[kk, ii, jj] - corr
                DDalpha = np.empty((3, 3))
                for ii in range(3):
                    for jj in range(3):
                        v = D2[63 + ii * 3 + jj, i, j, k]
                        for kk in range(3):
                            v -= GamP[kk, ii, jj] * dalpha[kk]
                        DDalpha[ii, jj] = v
                Lap_alpha = 0.0
                for kk in range(3):
                    for l in range(3):
                        Lap_alpha += gphys_inv[pair_idx(kk, l)] * DDalpha[kk, l]
                At_up = np.empty((3, 3))
                for ii in range(3):
                    for jj in range(3):
                        acc = 0.0
                        for kk in range(3):
                            for l in range(3):
                                acc += ginv[pair_idx(ii, kk)] * ginv[pair_idx(jj, l)] * At[pair_idx(kk, l)]
                        At_up[ii, jj] = acc
                At2 = 0.0
                for ii in range(3):
                    for jj in range(3):
                        At2 += At[pair_idx(ii, jj)] * At_up[ii, jj]
                Lap_phi = np.empty(2)
                for a in range(2):
                    tot = 0.0
                    for kk in range(3):
                        for l in range(3):
                            v = D2[72 + a * 9 + kk * 3 + l, i, j, k]
                            for mm in range(3):
                                v -= GamP[mm, kk, l] * Phi[a, mm]
                            tot += gphys_inv[pair_idx(kk, l)] * v
                    Lap_phi[a] = tot
                # advection of scalar fields via D
                def_adv = np.empty(3)
                adv_chi = 0.0
                adv_K = 0.0
                adv_alpha = 0.0
                for kk in range(3):
                    adv_chi += beta[kk] * D[kk, i, j, k]
                    adv_K += beta[kk] * D[33 + kk, i, j, k]
                    adv_alpha += beta[kk] * D[21 + kk, i, j, k]
                dbeta = np.empty((3, 3))
                for ii in range(3):
                    for ax in range(3):
                        dbeta[ii, ax] = D[24 + ii * 3 + ax, i, j, k]
                divb = dbeta[0, 0] + dbeta[1, 1] + dbeta[2, 2]
                # lie derivative helper for symmetric tensors, via S stencils
                # chi
                R[0, i, j, k] = adv_chi + (2.0 / 3.0) * chi * (alpha * K - divb)
                # gt
                for f in range(6):
                    ii, jj = PAIRS[f]
                    v = 0.0
                    for kk in range(3):
                        v += beta[kk] * D[3 + f * 3 + kk, i, j, k]
                    for m in range(3):
                        v += gt[pair_idx(m, ii)] * dbeta[m, jj] + gt[pair_idx(m, jj)] * dbeta[m, ii]
                    v -= (2.0 / 3.0) * gt[f] * divb
                    R[1 + f, i, j, k] = v - 2.0 * alpha * At[f]
                # K
                R[7, i, j, k] = adv_K - Lap_alpha + alpha * (At2 + K * K / 3.0) \
                    + 4.0 * np.pi * G * alpha * (rho + Str)
                # At
                Tij = np.empty(6)
                for f in range(6):
                    ii, jj = PAIRS[f]
                    Tij[f] = alpha * Rij[f] - DDalpha[ii, jj] - 8.0 * np.pi * G * alpha * Sij[f]
                trT = 0.0
                for f in range(6):
                    trT += gphys_inv[f] * Tij[f]
                for f in range(6):
                    ii, jj = PAIRS[f]
                    TF = Tij[f] - (1.0 / 3.0) * gphys[f] * trT
                    v = 0.0
                    for kk in range(3):
                        v += beta[kk] * D1b[f * 3 + kk, i, j, k]
                    for m in range(3):
                        v += At[pair_idx(m, ii)] * dbeta[m, jj] + At[pair_idx(m, jj)] * dbeta[m, ii]
                    v -= (2.0 / 3.0) * At[f] * divb
                    quad = 0.0
                    for m in range(3):
                        quad += At[pair_idx(ii, m)] * At_up[m, jj]
                    R[8 + f, i, j, k] = v + alpha * K * At[f] - 2.0 * alpha * quad + chi * TF
                # Gamma RHS
                GtA = np.empty(3)
                for ii in range(3):
                    acc = 0.0
                    for jj in range(3):
                        for kk in range(3):
                            acc += GamT[ii, jj, kk] * At_up[jj, kk]
                    GtA[ii] = acc
                rhsGam = np.empty(3)
                for ii in range(3):
                    v = 0.0
                    for kk in range(3):
                        v += beta[kk] * D[42 + ii * 3 + kk, i, j, k]
                    for m in range(3):
                        v -= Gam[m] * dbeta[m, ii]
                    v += (2.0 / 3.0) * Gam[ii] * divb
                    for jj in range(3):
                        for kk in range(3):
                            v += ginv[pair_idx(jj, kk)] * D2[90 + ii * 9 + jj * 3 + kk, i, j, k]
                    for jj in range(3):
                        for kk in range(3):
                            v += (1.0 / 3.0) * ginv[pair_idx(ii, jj)] * D2[90 + kk * 9 + jj * 3 + kk, i, j, k]
                    for jj in range(3):
                        v -= 2.0 * At_up[ii, jj] * dalpha[jj]
                    acc = GtA[ii]
                    for jj in range(3):
                        acc -= (2.0 / 3.0) * ginv[pair_idx(ii, jj)] * dK[jj]
                        acc -= 8.0 * np.pi * G * ginv[pair_idx(ii, jj)] * Si[jj]
                        acc -= 1.5 * At_up[ii, jj] * dlnchi[jj]
                    v += 2.0 * alpha * acc
                    rhsGam[ii] = v
                for ii in range(3):
                    R[14 + ii, i, j, k] = rhsGam[ii]
                # lapse
                if gauge_flag == 1:
                    R[17, i, j, k] = adv_alpha - alpha * alpha * K
                else:
                    R[17, i, j, k] = adv_alpha - 2.0 * alpha * K
                # shift / B
                for ii in range(3):
                    if freeze_flag:
                        R[18 + ii, i, j, k] = 0.0
                        R[21 + ii, i, j, k] = 0.0
                    else:
                        advb = 0.0
                        advB = 0.0
                        for kk in range(3):
                            advb += beta[kk] * D[24 + ii * 3 + kk, i, j, k]
                            advB += beta[kk] * D1b[18 + ii * 3 + kk, i, j, k]
                        R[18 + ii, i, j, k] = advb + 0.75 * B[ii]
                        R[21 + ii, i, j, k] = advB + rhsGam[ii] - eta * B[ii]
                # scalar
                Vp = 1.0 - 2.0 * s + 1.5 * s * s
                for a in range(2):
                    advp = 0.0
                    advPi = 0.0
                    for kk in range(3):
                        advp += beta[kk] * D[36 + a * 3 + kk, i, j, k]
                        advPi += beta[kk] * D1b[27 + a * 3 + kk, i, j, k]
                    Dal = 0.0
                    for kk in range(3):
                        for l in range(3):
                            Dal += gphys_inv[pair_idx(kk, l)] * dalpha[kk] * Phi[a, l]
                    R[24 + a, i, j, k] = alpha * Pi[a] + advp
                    R[26 + a, i, j, k] = advPi + alpha * Lap_phi[a] + Dal + alpha * K * Pi[a] - alpha * Vp * phi[a]


@njit(parallel=True, cache=True)
def ko_kernel(S, R, dx):
    n = S.shape[1]
    eps = 0.2
    for v in prange(28):
        for i in range(n):
            for j in range(n):
                for k in range(n):
                    tot = 0.0
                    # Original ko_diss: each axis contributes on its own
                    # slab (axis index in 3..n-4), other axes unrestricted.
                    if 3 <= i <= n - 4:
                        tot += (S[v, i + 3, j, k] - 6.0 * S[v, i + 2, j, k] + 15.0 * S[v, i + 1, j, k]
                                - 20.0 * S[v, i, j, k] + 15.0 * S[v, i - 1, j, k]
                                - 6.0 * S[v, i - 2, j, k] + S[v, i - 3, j, k])
                    if 3 <= j <= n - 4:
                        tot += (S[v, i, j + 3, k] - 6.0 * S[v, i, j + 2, k] + 15.0 * S[v, i, j + 1, k]
                                - 20.0 * S[v, i, j, k] + 15.0 * S[v, i, j - 1, k]
                                - 6.0 * S[v, i, j - 2, k] + S[v, i, j - 3, k])
                    if 3 <= k <= n - 4:
                        tot += (S[v, i, j, k + 3] - 6.0 * S[v, i, j, k + 2] + 15.0 * S[v, i, j, k + 1]
                                - 20.0 * S[v, i, j, k] + 15.0 * S[v, i, j, k - 1]
                                - 6.0 * S[v, i, j, k - 2] + S[v, i, j, k - 3])
                    R[v, i, j, k] += (eps / (64.0 * dx)) * tot


@njit(parallel=True, cache=True)
def enforce_kernel(S):
    n = S.shape[1]
    for i in prange(n):
        for j in range(n):
            for k in range(n):
                gt = np.empty(6)
                for f in range(6):
                    gt[f] = S[1 + f, i, j, k]
                gxx, gxy, gxz, gyy, gyz, gzz = gt[0], gt[1], gt[2], gt[3], gt[4], gt[5]
                det = (gxx * (gyy * gzz - gyz * gyz) - gxy * (gxy * gzz - gyz * gxz)
                       + gxz * (gxy * gyz - gyy * gxz))
                if det < 0.0:
                    det = -det
                if det < 1e-14:
                    det = 1e-14
                fac = det ** (-1.0 / 3.0)
                gt2 = np.empty(6)
                for f in range(6):
                    gt2[f] = gt[f] * fac
                gxx, gxy, gxz, gyy, gyz, gzz = gt2[0], gt2[1], gt2[2], gt2[3], gt2[4], gt2[5]
                det2 = (gxx * (gyy * gzz - gyz * gyz) - gxy * (gxy * gzz - gyz * gxz)
                        + gxz * (gxy * gyz - gyy * gxz))
                if det2 < 0.0:
                    det2 = -det2
                if det2 < 1e-14:
                    det2 = 1e-14
                ginv2 = np.empty(6)
                ginv2[0] = (gyy * gzz - gyz * gyz) / det2
                ginv2[1] = (gxz * gyz - gxy * gzz) / det2
                ginv2[2] = (gxy * gyz - gyy * gxz) / det2
                ginv2[3] = (gxx * gzz - gxz * gxz) / det2
                ginv2[4] = (gxy * gxz - gxx * gyz) / det2
                ginv2[5] = (gxx * gyy - gxy * gxy) / det2
                tr = 0.0
                for f in range(6):
                    tr += ginv2[f] * S[8 + f, i, j, k]
                for f in range(6):
                    S[1 + f, i, j, k] = gt2[f]
                    S[8 + f, i, j, k] = S[8 + f, i, j, k] - (1.0 / 3.0) * gt2[f] * tr



@njit(inline='always')
def dst(A, f, i, j, k, ax, dx):
    # 4th-order centred first derivative of field f of A along axis ax.
    # Valid only for interior points (2..n-3 in every axis); faces use dval.
    if ax == 0:
        return (-A[f, i + 2, j, k] + 8.0 * A[f, i + 1, j, k]
                - 8.0 * A[f, i - 1, j, k] + A[f, i - 2, j, k]) / (12.0 * dx)
    if ax == 1:
        return (-A[f, i, j + 2, k] + 8.0 * A[f, i, j + 1, k]
                - 8.0 * A[f, i, j - 1, k] + A[f, i, j - 2, k]) / (12.0 * dx)
    return (-A[f, i, j, k + 2] + 8.0 * A[f, i, j, k + 1]
            - 8.0 * A[f, i, j, k - 1] + A[f, i, j, k - 2]) / (12.0 * dx)


@njit(parallel=True, cache=True)
def derivs_interior_kernel(S, D, D1b, dx):
    # First derivatives at interior points only, inline stencils.
    # D layout: as in phaseB2nb (51 fields). D1b layout: 0..17 dAt
    # (f*3+ax), 18..26 dB (f*3+ax), 27..32 dPi (a*3+ax).
    n = S.shape[1]
    for i in prange(2, n - 2):
        for j in range(2, n - 2):
            for k in range(2, n - 2):
                for ax in range(3):
                    D[ax, i, j, k] = dst(S, 0, i, j, k, ax, dx)
                    D[21 + ax, i, j, k] = dst(S, 17, i, j, k, ax, dx)
                    D[33 + ax, i, j, k] = dst(S, 7, i, j, k, ax, dx)
                for f in range(6):
                    for ax in range(3):
                        D[3 + f * 3 + ax, i, j, k] = dst(S, 1 + f, i, j, k, ax, dx)
                        D1b[f * 3 + ax, i, j, k] = dst(S, 8 + f, i, j, k, ax, dx)
                for f in range(3):
                    for ax in range(3):
                        D[24 + f * 3 + ax, i, j, k] = dst(S, 18 + f, i, j, k, ax, dx)
                        D[42 + f * 3 + ax, i, j, k] = dst(S, 14 + f, i, j, k, ax, dx)
                        D1b[18 + f * 3 + ax, i, j, k] = dst(S, 21 + f, i, j, k, ax, dx)
                for a in range(2):
                    for ax in range(3):
                        D[36 + a * 3 + ax, i, j, k] = dst(S, 24 + a, i, j, k, ax, dx)
                        D1b[27 + a * 3 + ax, i, j, k] = dst(S, 26 + a, i, j, k, ax, dx)


@njit(parallel=True, cache=True)
def derivs_faces_kernel(S, D, D1b, dx, periodic):
    # First derivatives at non-interior points only, via original dval.
    n = S.shape[1]
    for i in prange(n):
        for j in range(n):
            for k in range(n):
                if 2 <= i <= n - 3 and 2 <= j <= n - 3 and 2 <= k <= n - 3:
                    continue
                for ax in range(3):
                    D[ax, i, j, k] = dval(S[0], i, j, k, ax, dx, n, periodic)
                    D[21 + ax, i, j, k] = dval(S[17], i, j, k, ax, dx, n, periodic)
                    D[33 + ax, i, j, k] = dval(S[7], i, j, k, ax, dx, n, periodic)
                for f in range(6):
                    for ax in range(3):
                        D[3 + f * 3 + ax, i, j, k] = dval(S[1 + f], i, j, k, ax, dx, n, periodic)
                        D1b[f * 3 + ax, i, j, k] = dval(S[8 + f], i, j, k, ax, dx, n, periodic)
                for f in range(3):
                    for ax in range(3):
                        D[24 + f * 3 + ax, i, j, k] = dval(S[18 + f], i, j, k, ax, dx, n, periodic)
                        D[42 + f * 3 + ax, i, j, k] = dval(S[14 + f], i, j, k, ax, dx, n, periodic)
                        D1b[18 + f * 3 + ax, i, j, k] = dval(S[21 + f], i, j, k, ax, dx, n, periodic)
                for a in range(2):
                    for ax in range(3):
                        D[36 + a * 3 + ax, i, j, k] = dval(S[24 + a], i, j, k, ax, dx, n, periodic)
                        D1b[27 + a * 3 + ax, i, j, k] = dval(S[26 + a], i, j, k, ax, dx, n, periodic)


@njit(parallel=True, cache=True)
def d2_interior_kernel(D, D2, dx):
    # Second derivatives at interior points only, inline stencils.
    # D2 layout: 0..53 d2gt (f*9+l*3+m), 54..62 d2chi (ii*3+jj),
    # 63..71 d2alpha (ii*3+jj), 72..89 d2phi (a*9+kk*3+l),
    # 90..116 d2beta (ii*9+jj*3+kk).
    n = D.shape[1]
    for i in prange(2, n - 2):
        for j in range(2, n - 2):
            for k in range(2, n - 2):
                for f in range(6):
                    for l in range(3):
                        for m in range(3):
                            D2[f * 9 + l * 3 + m, i, j, k] = dst(D, 3 + f * 3 + l, i, j, k, m, dx)
                for ii in range(3):
                    for jj in range(3):
                        D2[54 + ii * 3 + jj, i, j, k] = dst(D, ii, i, j, k, jj, dx)
                        D2[63 + ii * 3 + jj, i, j, k] = dst(D, 21 + ii, i, j, k, jj, dx)
                for a in range(2):
                    for kk in range(3):
                        for l in range(3):
                            D2[72 + a * 9 + kk * 3 + l, i, j, k] = dst(D, 36 + a * 3 + kk, i, j, k, l, dx)
                for ii in range(3):
                    for jj in range(3):
                        for kk in range(3):
                            D2[90 + ii * 9 + jj * 3 + kk, i, j, k] = dst(D, 24 + ii * 3 + jj, i, j, k, kk, dx)


@njit(parallel=True, cache=True)
def d2_faces_kernel(D, D2, dx, periodic):
    # Second derivatives at non-interior points only, via original dval.
    n = D.shape[1]
    for i in prange(n):
        for j in range(n):
            for k in range(n):
                if 2 <= i <= n - 3 and 2 <= j <= n - 3 and 2 <= k <= n - 3:
                    continue
                for f in range(6):
                    for l in range(3):
                        for m in range(3):
                            D2[f * 9 + l * 3 + m, i, j, k] = dval(D[3 + f * 3 + l], i, j, k, m, dx, n, periodic)
                for ii in range(3):
                    for jj in range(3):
                        D2[54 + ii * 3 + jj, i, j, k] = dval(D[ii], i, j, k, jj, dx, n, periodic)
                        D2[63 + ii * 3 + jj, i, j, k] = dval(D[21 + ii], i, j, k, jj, dx, n, periodic)
                for a in range(2):
                    for kk in range(3):
                        for l in range(3):
                            D2[72 + a * 9 + kk * 3 + l, i, j, k] = dval(D[36 + a * 3 + kk], i, j, k, l, dx, n, periodic)
                for ii in range(3):
                    for jj in range(3):
                        for kk in range(3):
                            D2[90 + ii * 9 + jj * 3 + kk, i, j, k] = dval(D[24 + ii * 3 + jj], i, j, k, kk, dx, n, periodic)


@njit(parallel=True, cache=True)
def stage_kernel(out, S, k, c):
    n = S.shape[1]
    for v in prange(28):
        for i in range(n):
            for j in range(n):
                for kk in range(n):
                    out[v, i, j, kk] = S[v, i, j, kk] + c * k[v, i, j, kk]


@njit(parallel=True, cache=True)
def combine_kernel(out, S, k1, k2, k3, k4, dt):
    n = S.shape[1]
    for v in prange(28):
        for i in range(n):
            for j in range(n):
                for kk in range(n):
                    out[v, i, j, kk] = S[v, i, j, kk] + dt / 6.0 * (
                        k1[v, i, j, kk] + 2.0 * k2[v, i, j, kk]
                        + 2.0 * k3[v, i, j, kk] + k4[v, i, j, kk])


class NB:
    """Workspace holding scratch buffers for one grid size. No copies:
    rhs writes into a caller-supplied buffer; rk4_step returns its
    internal out buffer (valid until the next call on this object)."""

    def __init__(self, n):
        self.D = np.zeros((51, n, n, n))
        self.D1b = np.zeros((33, n, n, n))
        self.D2 = np.zeros((117, n, n, n))
        self.k1 = np.zeros((28, n, n, n))
        self.k2 = np.zeros((28, n, n, n))
        self.k3 = np.zeros((28, n, n, n))
        self.k4 = np.zeros((28, n, n, n))
        self.s2 = np.zeros((28, n, n, n))
        self.s3 = np.zeros((28, n, n, n))
        self.s4 = np.zeros((28, n, n, n))
        self.out = np.zeros((28, n, n, n))

    def rhs(self, S, out, dx, G, periodic=False, gauge='1plog', eta=1.5, freeze_shift=False):
        derivs_faces_kernel(S, self.D, self.D1b, dx, periodic)
        derivs_interior_kernel(S, self.D, self.D1b, dx)
        d2_faces_kernel(self.D, self.D2, dx, periodic)
        d2_interior_kernel(self.D, self.D2, dx)
        physics_kernel(S, self.D, self.D1b, self.D2, out, dx, G,
                       1 if gauge == 'harmonic' else 0, eta, freeze_shift, periodic)
        ko_kernel(S, out, dx)
        return out

    def rk4_step(self, S, dx, dt, G, periodic=False, gauge='1plog', eta=1.5, freeze_shift=False):
        self.rhs(S, self.k1, dx, G, periodic, gauge, eta, freeze_shift)
        stage_kernel(self.s2, S, self.k1, 0.5 * dt)
        enforce_kernel(self.s2)
        self.rhs(self.s2, self.k2, dx, G, periodic, gauge, eta, freeze_shift)
        stage_kernel(self.s3, S, self.k2, 0.5 * dt)
        enforce_kernel(self.s3)
        self.rhs(self.s3, self.k3, dx, G, periodic, gauge, eta, freeze_shift)
        stage_kernel(self.s4, S, self.k3, dt)
        enforce_kernel(self.s4)
        self.rhs(self.s4, self.k4, dx, G, periodic, gauge, eta, freeze_shift)
        combine_kernel(self.out, S, self.k1, self.k2, self.k3, self.k4, dt)
        enforce_kernel(self.out)
        return self.out
