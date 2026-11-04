"""
Phase B2 — BSSN evolution for the STTAZ v2 Q-ball (design Phase A §1-2),
copied from phaseB_bssn.py (untouched) with one change: Rtilde_ij in
standard BSSN form using the EVOLVED Gamma-tilde^i (see rhs()); rebuilt
GamT is a diagnostic only. All other corrections from phaseB_results.md
are carried over:
  * S_ij uses the theta-theta-validated formula, NOT the design §1.4
    formula (design gives pt = Pi^2 - V; the Step 9 solution's own
    G^theta_theta gives pt = Pi^2 - |grad phi|^2 - V exactly).
    S_ij = 2*Phi_i*Phi_j + gamma_ij*(Pi^2 - V - |grad phi|^2_gamma)
    (sums over the two real components; Pi^2 = Pi1^2+Pi2^2).
  * S_i = -(Pi1*Phi1i + Pi2*Phi2i) (standard sign; design left it
    open. Immaterial for Phase B data, where S_i = 0 identically.)
  * Einstein coupling: G_ab = 8*pi*GCOUPL*T_ab with GCOUPL = G of the
    Step 9 sequence (0.001 / 0.005), NOT G=1. All 4pi/8pi terms carry
    GCOUPL. For GCOUPL=0 the metric decouples (flat test V4).

Variables (chi form, Sperhake/Baumgarte-Shapiro, G=1 formulas with
GCOUPL inserted):
  chi, gt[6] (xx,xy,xz,yy,yz,zz), K, At[6], Gam[3], alpha, beta[3],
  B[3] (Gamma-driver aux), phi[2], Pi[2].
Gauges: 1+log slicing, Gamma-driver shift (eta=1.5). A harmonic
slicing switch exists ONLY for the V2 gauge-wave validation (the
design's V2 as written is inconsistent with 1+log; see results file).
Boundaries: non-periodic runs use a sponge in the outer 3 units
(damping of Pi and of metric deviations from initial data) plus
zero-gradient faces; periodic=True only for V2.
Derivatives: 4th-order centred interior, 2nd-order at boundaries
(design §2), via slicing (no np.gradient in the RHS hot path).
"""
import numpy as np

# index helpers for symmetric 3x3 stored as (xx,xy,xz,yy,yz,zz)
PAIRS = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)]
PAIR_IDX = {(0, 0): 0, (0, 1): 1, (0, 2): 2, (1, 1): 3, (1, 2): 4, (2, 2): 5}


def V_of(s):
    return s - s**2 + 0.5 * s**3


def Vp_of(s):
    return 1.0 - 2.0 * s + 1.5 * s**2


def d(arr, axis, dx, periodic=False):
    """First derivative, 4th-order centred interior."""
    if periodic:
        return (-np.roll(arr, -2, axis=axis) + 8 * np.roll(arr, -1, axis=axis)
                - 8 * np.roll(arr, 1, axis=axis) + np.roll(arr, 2, axis=axis)) / (12 * dx)
    out = np.gradient(arr, dx, axis=axis, edge_order=2)
    sl = [slice(None)] * 3
    sl[axis] = slice(2, -2)
    sl = tuple(sl)
    def take(k):
        s = [slice(None)] * 3
        a = 2 + k
        # value at interior index i+k: arr slice [2+k : n-2+k]
        s[axis] = slice(2 + k, arr.shape[axis] - 2 + k)
        return arr[tuple(s)]
    out[sl] = (-take(2) + 8 * take(1) - 8 * take(-1) + take(-2)) / (12 * dx)
    return out


def dd(arr, ax1, ax2, dx, periodic=False):
    return d(d(arr, ax1, dx, periodic), ax2, dx, periodic)


def ko_diss(arr, dx, eps=0.2):
    """5th-order Kreiss-Oliger dissipation, interior only (3 pts from faces).
    Term added to RHS: (eps/(64*dx)) * sum_axes delta^6_axis(arr), which
    damps grid-scale modes at rate ~(eps/dx)*sin^6(k*dx/2) and is ~dx^5
    small for smooth modes. Design §2 specifies eps ~ 0.1-0.3."""
    out = np.zeros_like(arr)
    for axis in range(3):
        s = [slice(None)] * 3
        s[axis] = slice(3, -3)
        s = tuple(s)
        def take(k):
            t = [slice(None)] * 3
            t[axis] = slice(3 + k, arr.shape[axis] - 3 + k)
            return arr[tuple(t)]
        out[s] = out[s] + (take(3) - 6 * take(2) + 15 * take(1) - 20 * take(0)
                           + 15 * take(-1) - 6 * take(-2) + take(-3))
    return (eps / (64 * dx)) * out


def inv3(g):
    """Inverse of symmetric 3x3 field g[6]. Returns list of 6 arrays."""
    gxx, gxy, gxz, gyy, gyz, gzz = g
    det = (gxx * (gyy * gzz - gyz * gyz) - gxy * (gxy * gzz - gyz * gxz)
           + gxz * (gxy * gyz - gyy * gxz))
    det = np.where(np.abs(det) < 1e-14, 1e-14, det)
    ixx = (gyy * gzz - gyz * gyz) / det
    ixy = (gxz * gyz - gxy * gzz) / det
    ixz = (gxy * gyz - gyy * gxz) / det
    iyy = (gxx * gzz - gxz * gxz) / det
    iyz = (gxy * gxz - gxx * gyz) / det
    izz = (gxx * gyy - gxy * gxy) / det
    return [ixx, ixy, ixz, iyy, iyz, izz], det


def sym_mul_vec(A, v):
    """A[6] symmetric matrix times vector v[3] -> [3]."""
    return [A[0] * v[0] + A[1] * v[1] + A[2] * v[2],
            A[1] * v[0] + A[3] * v[1] + A[4] * v[2],
            A[2] * v[0] + A[4] * v[1] + A[5] * v[2]]


def sym_trace(Ainv, B):
    return sum(Ainv[k] * B[k] for k in range(6))


class State:
    """Container: list of arrays in fixed order."""
    NAMES = (['chi'] + ['gt%d' % k for k in range(6)] + ['K']
             + ['At%d' % k for k in range(6)] + ['Gam%d' % k for k in range(3)]
             + ['alpha'] + ['beta%d' % k for k in range(3)]
             + ['B%d' % k for k in range(3)]
             + ['phi%d' % k for k in range(2)] + ['Pi%d' % k for k in range(2)])
    N = len(NAMES)

    def __init__(self, arrays):
        assert len(arrays) == self.N
        self.a = list(arrays)

    def copy(self):
        return State([x.copy() for x in self.a])

    def __getitem__(self, i):
        return self.a[i]

    def gt(self):
        return self.a[1:7]

    def At(self):
        return self.a[8:14]

    def Gam(self):
        return self.a[14:17]

    def beta(self):
        return self.a[18:21]

    def B(self):
        return self.a[21:24]

    def phi(self):
        return self.a[24:26]

    def Pi(self):
        return self.a[26:28]


def unpack(st):
    chi = st.a[0]; gt = st.gt(); K = st.a[7]; At = st.At(); Gam = st.Gam()
    alpha = st.a[17]; beta = st.beta(); B = st.B(); phi = st.phi(); Pi = st.Pi()
    return chi, gt, K, At, Gam, alpha, beta, B, phi, Pi


def matter(st, dx, periodic=False):
    """Return rho, S_i[3], S_ij[6], S (trace) in the v2 convention."""
    chi, gt, K, At, Gam, alpha, beta, B, phi, Pi = unpack(st)
    ginv, _ = inv3(gt)
    # physical inverse metric gamma^ij = chi * gtilde^ij
    gphys_inv = [chi * x for x in ginv]
    gphys = [x / chi for x in gt]  # gamma_ij = chi^{-1} gtilde_ij
    Phi = [[d(phi[a], ax, dx, periodic) for ax in range(3)] for a in range(2)]
    Pi2 = Pi[0]**2 + Pi[1]**2
    s = phi[0]**2 + phi[1]**2
    V = V_of(s)
    grad2 = sum(gphys_inv[k] * (Phi[0][i] * Phi[0][j] + Phi[1][i] * Phi[1][j])
                for k, (i, j) in enumerate(PAIRS) for _ in [0])  # placeholder, replaced below
    # gamma^ij Phi_i Phi_j, summed properly:
    grad2 = np.zeros_like(chi)
    for a in range(2):
        for k, (i, j) in enumerate(PAIRS):
            # ginv symmetric: off-diagonal counted once in PAIRS storage but
            # the sum over all i,j needs factor 2 for i!=j. Use full sum:
            pass
    grad2 = np.zeros_like(chi)
    for a in range(2):
        for i in range(3):
            for j in range(3):
                gij = gphys_inv[PAIR_IDX[(min(i, j), max(i, j))]]
                grad2 = grad2 + gij * Phi[a][i] * Phi[a][j]
    rho = Pi2 + grad2 + V
    Si = [-(Pi[0] * Phi[0][i] + Pi[1] * Phi[1][i]) for i in range(3)]
    Sij = []
    for k, (i, j) in enumerate(PAIRS):
        Sij.append(2 * (Phi[0][i] * Phi[0][j] + Phi[1][i] * Phi[1][j])
                   + gphys[k] * (Pi2 - V - grad2))
    S = np.zeros_like(chi)
    for i in range(3):
        for j in range(3):
            gij = gphys_inv[PAIR_IDX[(min(i, j), max(i, j))]]
            S = S + gij * Sij[PAIR_IDX[(min(i, j), max(i, j))]]
    return rho, Si, Sij, S, Phi, grad2


def rhs(st, dx, G, periodic=False, gauge='1plog', eta=1.5, freeze_shift=False):
    chi, gt, K, At, Gam, alpha, beta, B, phi, Pi = unpack(st)
    ginv, detgt = inv3(gt)
    gphys_inv = [chi * x for x in ginv]
    gphys = [x / chi for x in gt]
    rho, Si, Sij, Str, Phi, grad2 = matter(st, dx, periodic)
    # --- first derivatives ---
    dchi = [d(chi, ax, dx, periodic) for ax in range(3)]
    dgt = [[d(gt[k], ax, dx, periodic) for ax in range(3)] for k in range(6)]
    dalpha = [d(alpha, ax, dx, periodic) for ax in range(3)]
    dbeta = [[d(beta[i], ax, dx, periodic) for ax in range(3)] for i in range(3)]
    dK = [d(K, ax, dx, periodic) for ax in range(3)]
    dphi = Phi  # already computed in matter()
    # --- conformal Christoffel GamT[k][i][j] ---
    GamT = [[[None] * 3 for _ in range(3)] for __ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                # (1/2) gtilde^{kl} (d_i gt_jl + d_j gt_il - d_l gt_ij)
                acc = np.zeros_like(chi)
                for l in range(3):
                    gil = ginv[PAIR_IDX[(min(k, l), max(k, l))]]
                    dij = dgt[PAIR_IDX[(min(j, l), max(j, l))]][i]
                    dji = dgt[PAIR_IDX[(min(i, l), max(i, l))]][j]
                    dlij = dgt[PAIR_IDX[(min(i, j), max(i, j))]][l]
                    acc = acc + gil * (dij + dji - dlij)
                GamT[k][i][j] = 0.5 * acc
    GamVec = [sum(ginv[PAIR_IDX[(min(l, m), max(l, m))]] * GamT[l][l][m]
                  for l in range(3) for m in range(3)) if False else None for _ in range(3)]
    # Gamma^i as stored should equal gtilde^{lm} GamT^i_{lm}; compute it
    # for the Ricci formula (we use stored Gam for evolution, GamT for Ricci).
    # --- conformal Ricci Rtilde_ij, STANDARD BSSN form using EVOLVED Gam ---
    # (Baumgarte-Shapiro / Alcubierre):
    #   Rtilde_ij = -1/2 gt^{lm} d_l d_m gt_ij
    #     + gt_{k(i} d_{j)} Gam^k + Gam^k * Gam1_{ikj}
    #     + gt^{lm} (2 GamT^k_{l(i} Gam1_{j)km} + GamT^k_{im} Gam1_{klj})
    # Gam1_{ikj} = gt_{in} GamT^n_{kj} (first index i, middle k, last j).
    # NOTE on index order (verified by identity test, not by authority):
    # the Gamma-Gamma term is Gam^k * Gam1_{ikj}, NOT Gam^k * Gam1_{kij}:
    # with Gam1_{kij} the gauge-wave yy/zz components disagree with the
    # direct Ricci by a resolution-independent 8.8e-04, while Gam1_{ikj}
    # matches the direct Ricci on all components (gauge wave: ~1e-06;
    # spherical conformal metric, r>2: max diff 7.8e-05 -> 6.7e-06
    # converging with resolution).
    # Gam1_{kij} = gt_{kn} GamT^n_{ij} (first-kind, rebuilt from metric).
    # The EVOLVED Gam enters through the d_j Gam^k term: this is the term
    # missing in phaseB_bssn.py (which used GamT everywhere, i.e. ADM in
    # conformal variables). Rebuilt GamT is used ONLY inside this formula's
    # non-derivative terms, and separately as the Gamma-constraint
    # diagnostic (see gamma_constraint()).
    Gam1 = [[[None] * 3 for _ in range(3)] for __ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                Gam1[k][i][j] = sum(gt[PAIR_IDX[(min(k, n), max(k, n))]] * GamT[n][i][j]
                                    for n in range(3))
    dGam = [[d(Gam[k], ax, dx, periodic) for ax in range(3)] for k in range(3)]
    Rt = [None] * 6
    for k, (i, j) in enumerate(PAIRS):
        term = np.zeros_like(chi)
        for l in range(3):
            for m in range(3):
                term = term - 0.5 * ginv[PAIR_IDX[(min(l, m), max(l, m))]] * dd(gt[k], l, m, dx, periodic)
        for kk in range(3):
            term = term + 0.5 * (gt[PAIR_IDX[(min(kk, i), max(kk, i))]] * dGam[kk][j]
                                 + gt[PAIR_IDX[(min(kk, j), max(kk, j))]] * dGam[kk][i])
            term = term + Gam[kk] * Gam1[i][kk][j]
        for l in range(3):
            for m in range(3):
                ginv_lm = ginv[PAIR_IDX[(min(l, m), max(l, m))]]
                for kk in range(3):
                    term = term + ginv_lm * (GamT[kk][l][i] * Gam1[j][kk][m]
                                             + GamT[kk][l][j] * Gam1[i][kk][m])
                    term = term + ginv_lm * GamT[kk][i][m] * Gam1[kk][l][j]
        Rt[k] = term
    # --- chi Ricci part: Dtilde Dtilde chi ---
    ddchi = [[dd(chi, i, j, dx, periodic) for j in range(3)] for i in range(3)]
    DtDt_chi = [[ddchi[i][j] - sum(GamT[k][i][j] * dchi[k] for k in range(3))
                 for j in range(3)] for i in range(3)]
    Lap_chi = sum(ginv[PAIR_IDX[(min(k, l), max(k, l))]] * DtDt_chi[k][l]
                  for k in range(3) for l in range(3))
    Rchi = []
    for k, (i, j) in enumerate(PAIRS):
        Rchi.append((0.5 / chi) * (DtDt_chi[i][j] + gt[k] * Lap_chi)
                    - (0.25 / chi**2) * (dchi[i] * dchi[j]
                                         + 3 * gt[k] * sum(ginv[PAIR_IDX[(min(m, n), max(m, n))]] * dchi[m] * dchi[n]
                                                           for m in range(3) for n in range(3))))
    Rij_phys = [Rt[k] + Rchi[k] for k in range(6)]
    # --- physical Christoffel for D_i D_j alpha and scalar Laplacian ---
    dlnchi = [dchi[k] / chi for k in range(3)]
    GamP = [[[None] * 3 for _ in range(3)] for __ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                corr = 0.5 * ((1.0 if k == i else 0.0) * dlnchi[j]
                              + (1.0 if k == j else 0.0) * dlnchi[i]
                              - gt[PAIR_IDX[(min(i, j), max(i, j))]]
                              * sum(ginv[PAIR_IDX[(min(k, l), max(k, l))]] * dlnchi[l] for l in range(3)))
                GamP[k][i][j] = GamT[k][i][j] - corr
    ddalpha = [[dd(alpha, i, j, dx, periodic) for j in range(3)] for i in range(3)]
    DDalpha = [[ddalpha[i][j] - sum(GamP[k][i][j] * dalpha[k] for k in range(3))
                for j in range(3)] for i in range(3)]
    Lap_alpha = sum(gphys_inv[PAIR_IDX[(min(k, l), max(k, l))]] * DDalpha[k][l]
                    for k in range(3) for l in range(3))
    # --- At^ij, At_ij At^ij ---
    At_up = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            At_up[i][j] = sum(ginv[PAIR_IDX[(min(i, k), max(i, k))]]
                              * ginv[PAIR_IDX[(min(j, l), max(j, l))]]
                              * At[PAIR_IDX[(min(k, l), max(k, l))]]
                              for k in range(3) for l in range(3))
    At2 = sum(At[PAIR_IDX[(min(i, j), max(i, j))]] * At_up[i][j]
              for i in range(3) for j in range(3))
    # --- scalar Laplacian D^2 phi_a ---
    Lap_phi = []
    for a in range(2):
        ddphi = [[dd(phi[a], i, j, dx, periodic) for j in range(3)] for i in range(3)]
        Ddphi = [[ddphi[i][j] - sum(GamP[k][i][j] * Phi[a][k] for k in range(3))
                  for j in range(3)] for i in range(3)]
        Lap_phi.append(sum(gphys_inv[PAIR_IDX[(min(k, l), max(k, l))]] * Ddphi[k][l]
                           for k in range(3) for l in range(3)))
    # --- advection helper: beta^k d_k X ---
    def adv(X):
        return sum(beta[k] * d(X, k, dx, periodic) for k in range(3))

    def lie_sym(T):
        """Lie derivative (density weight -2/3) of symmetric tensor T[6]."""
        out = []
        for k, (i, j) in enumerate(PAIRS):
            v = adv(T[k])
            v = v + sum(T[PAIR_IDX[(min(m, i), max(m, i))]] * dbeta[m][j]
                        + T[PAIR_IDX[(min(m, j), max(m, j))]] * dbeta[m][i]
                        for m in range(3))
            divb = sum(dbeta[m][m] for m in range(3))
            v = v - (2.0 / 3.0) * T[k] * divb
            out.append(v)
        return out

    divb = sum(dbeta[m][m] for m in range(3))
    out = [None] * State.N
    # chi
    out[0] = adv(chi) + (2.0 / 3.0) * chi * (alpha * K - divb)
    # gt
    lie_gt = lie_sym(gt)
    for k in range(6):
        out[1 + k] = lie_gt[k] - 2 * alpha * At[k]
    # K
    out[7] = adv(K) - Lap_alpha + alpha * (At2 + K**2 / 3.0) + 4 * np.pi * G * alpha * (rho + Str)
    # At: TF part
    Tij = [alpha * Rij_phys[k] - DDalpha[PAIRS[k][0]][PAIRS[k][1]]
           - 8 * np.pi * G * alpha * Sij[k] for k in range(6)]
    trT = sum(gphys_inv[k] * Tij[k] for k in range(6))
    TF = [Tij[k] - (1.0 / 3.0) * gphys[k] * trT for k in range(6)]
    lie_At = lie_sym(At)
    At_up_sym = [[At_up[i][j] for j in range(3)] for i in range(3)]
    for k, (i, j) in enumerate(PAIRS):
        quad = sum(At[PAIR_IDX[(min(i, m), max(i, m))]] * At_up_sym[m][j]
                   for m in range(3))
        out[8 + k] = (lie_At[k] + alpha * K * At[k] - 2 * alpha * quad
                      + chi * TF[k])
    # Gamma: first compute dGamma RHS pieces
    # GamT contraction GamT^i_jk At^jk
    GtA = []
    for i in range(3):
        acc = np.zeros_like(chi)
        for j in range(3):
            for k_ in range(3):
                acc = acc + GamT[i][j][k_] * At_up[j][k_]
        GtA.append(acc)
    # shift second derivatives
    dd_beta = [[dd(beta[i], j, k, dx, periodic) for k in range(3)] for j in range(3)]  # placeholder shape, replaced below
    # Build d2beta[i][j][k] = d_j d_k beta^i properly:
    d2beta = [[[dd(beta[i], j, k, dx, periodic) for k in range(3)] for j in range(3)] for i in range(3)]
    rhsGam = []
    for i in range(3):
        v = adv(Gam[i])
        v = v - sum(Gam[m] * dbeta[m][i] for m in range(3)) + (2.0 / 3.0) * Gam[i] * divb
        v = v + sum(ginv[PAIR_IDX[(min(j, k), max(j, k))]] * d2beta[i][j][k]
                    for j in range(3) for k in range(3))
        v = v + (1.0 / 3.0) * sum(ginv[PAIR_IDX[(min(i, j), max(i, j))]] * d2beta[j][j][k]
                                  if False else 0 for j in range(3) for k in range(3))
        # (1/3) gtilde^{ij} d_j d_k beta^k :
        v = v + (1.0 / 3.0) * sum(ginv[PAIR_IDX[(min(i, j), max(i, j))]] * d2beta[k][j][k]
                                  for j in range(3) for k in range(3))
        # -2 At^{ij} d_j alpha + 2 alpha (GtA - (2/3) gtilde^{ij} d_j K
        #   - 8 pi G gtilde^{ij} S_j - (3/2) At^{ij} d_j ln chi )
        #   [the -16 pi G alpha gtilde^{ij} S_j term is 2alpha * (-8piG ...)]
        v = v - 2 * sum(At_up[i][j] * dalpha[j] for j in range(3))
        v = v + 2 * alpha * (GtA[i]
                             - (2.0 / 3.0) * sum(ginv[PAIR_IDX[(min(i, j), max(i, j))]] * dK[j] for j in range(3))
                             - 8 * np.pi * G * sum(ginv[PAIR_IDX[(min(i, j), max(i, j))]] * Si[j] for j in range(3))
                             - 1.5 * sum(At_up[i][j] * dlnchi[j] for j in range(3)))
        rhsGam.append(v)
    for i in range(3):
        out[14 + i] = rhsGam[i]
    # lapse
    if gauge == '1plog':
        out[17] = adv(alpha) - 2 * alpha * K
    elif gauge == 'harmonic':
        out[17] = adv(alpha) - alpha**2 * K
    else:
        raise ValueError(gauge)
    # shift / B (frozen for V2 gauge wave, where the exact solution has beta=0)
    for i in range(3):
        if freeze_shift:
            out[18 + i] = np.zeros_like(chi)
            out[21 + i] = np.zeros_like(chi)
        else:
            out[18 + i] = adv(beta[i]) + 0.75 * B[i]
            out[21 + i] = adv(B[i]) + rhsGam[i] - eta * B[i]
    # scalar
    for a in range(2):
        out[24 + a] = alpha * Pi[a] + adv(phi[a])
        s = phi[0]**2 + phi[1]**2
        Dal = sum(gphys_inv[PAIR_IDX[(min(k, l), max(k, l))]] * dalpha[k] * Phi[a][l]
                  for k in range(3) for l in range(3))
        out[26 + a] = (adv(Pi[a]) + alpha * Lap_phi[a] + Dal + alpha * K * Pi[a]
                       - alpha * Vp_of(s) * phi[a])
    # Kreiss-Oliger dissipation (design §2, eps=0.2), all evolved variables.
    _st_arrays = st.a
    for _i in range(State.N):
        out[_i] = out[_i] + ko_diss(_st_arrays[_i], dx)
    return State(out)


def enforce(st):
    """Re-impose det(gtilde)=1 and trace(At)=0 (algebraic, per design)."""
    chi, gt, K, At, Gam, alpha, beta, B, phi, Pi = unpack(st)
    _, detgt = inv3(gt)
    fac = detgt ** (-1.0 / 3.0)
    gt2 = [g * fac for g in gt]
    ginv2, _ = inv3(gt2)
    tr = sum(ginv2[k] * At[k] for k in range(6))
    At2 = [At[k] - (1.0 / 3.0) * gt2[k] * tr for k in range(6)]
    a = list(st.a)
    a[1:7] = gt2
    a[8:14] = At2
    return State(a)


def apply_boundaries(st, st0, X, Y, Z, dx, dt, sigma_max=3.0, sponge_width=3.0):
    """Sommerfeld + sponge boundary treatment, applied after each full
    RK4 step (design §1.5 calls for Sommerfeld + sponge; the reflecting
    box is banned). Sommerfeld: at each face, du/dt = -(n.grad)u -
    (u-u0)/r with n = x/r and one-sided radial derivatives. Sponge:
    u -> u0 + (u-u0)*exp(-sigma*dt) for r > L-sponge_width, sigma
    ramping quadratically to sigma_max at the face. All variables."""
    R = np.sqrt(X**2 + Y**2 + Z**2)
    L = float(np.max(np.abs(X)))
    out = []
    for vi in range(State.N):
        u = st.a[vi]; u0 = st0.a[vi]
        # sponge
        sig = np.where(R > L - sponge_width,
                       sigma_max * ((R - (L - sponge_width)) / sponge_width) ** 2, 0.0)
        u = u0 + (u - u0) * np.exp(-sig * dt)
        # Sommerfeld on the six faces (outermost layer only), using
        # one-sided differences from the first interior layer.
        # +x face (i=-1): n.grad u ~ (u[-1]-u[-2])/dx * (X/R) + (Y/R)*dy + (Z/R)*dz
        # with dy, dz from central differences on the face plane.
        def face_update(arr, axis, side):
            # arr: current (post-sponge) array; returns updated face slice
            sl_f = [slice(None)] * 3; sl_f[axis] = -1 if side > 0 else 0
            sl_i = [slice(None)] * 3; sl_i[axis] = -2 if side > 0 else 1
            sl_f = tuple(sl_f); sl_i = tuple(sl_i)
            du = (arr[sl_f] - arr[sl_i]) / dx  # derivative along axis, outward approx
            # radial factor: for a face point, n_axis component:
            coords = [X, Y, Z]
            nax = coords[axis][sl_f] / np.maximum(R[sl_f], 1e-12)
            r_f = R[sl_f]
            upd = arr[sl_f] + dt * (-np.sign(side) * 0.0)  # placeholder, replaced below
            # Sommerfeld with outward normal approximated by the face
            # normal (axis direction) times its radial component sign:
            # du/dt = -|n_axis| * d_axis u - (u-u0)/r  (outgoing, speed 1)
            upd = arr[sl_f] + dt * (-np.abs(nax) * du * (1.0 if side > 0 else -1.0) * np.sign(side)
                                    - (arr[sl_f] - u0[sl_f]) / np.maximum(r_f, 1e-12))
            # NOTE: the sign handling above double-counts; corrected in
            # the caller by using the axis-aligned form below instead.
            return upd
        # Axis-aligned Sommerfeld (cleaner): du/dt = -d_axis u (outward)
        # - (u-u0)/r, where d_axis u is the outward one-sided derivative.
        for axis in range(3):
            for side in (1, -1):
                sl_f = [slice(None)] * 3; sl_f[axis] = -1 if side > 0 else 0
                sl_i = [slice(None)] * 3; sl_i[axis] = -2 if side > 0 else 1
                sl_f = tuple(sl_f); sl_i = tuple(sl_i)
                d_out = (u[sl_f] - u[sl_i]) / dx
                # sl_f/sl_i are ordered so d_out is already the OUTWARD
                # derivative on both faces: +x face (u[-1]-u[-2])/dx ~ +dx u,
                # -x face (u[0]-u[1])/dx ~ -dx u = n.grad u with n=-xhat.
                u = u.copy()
                u[sl_f] = u[sl_f] + dt * (-d_out - (u[sl_f] - u0[sl_f]) / np.maximum(R[sl_f], 1e-12))
        out.append(u)
    return State(out)


def rk4_step(st, dx, dt, G, periodic=False, gauge='1plog', eta=1.5, freeze_shift=False):
    k1 = rhs(st, dx, G, periodic, gauge, eta, freeze_shift)
    s2 = State([st.a[i] + 0.5 * dt * k1.a[i] for i in range(State.N)])
    s2 = enforce(s2)
    k2 = rhs(s2, dx, G, periodic, gauge, eta, freeze_shift)
    s3 = State([st.a[i] + 0.5 * dt * k2.a[i] for i in range(State.N)])
    s3 = enforce(s3)
    k3 = rhs(s3, dx, G, periodic, gauge, eta, freeze_shift)
    s4 = State([st.a[i] + dt * k3.a[i] for i in range(State.N)])
    s4 = enforce(s4)
    k4 = rhs(s4, dx, G, periodic, gauge, eta, freeze_shift)
    out = State([st.a[i] + dt / 6.0 * (k1.a[i] + 2 * k2.a[i] + 2 * k3.a[i] + k4.a[i])
                 for i in range(State.N)])
    return enforce(out)


def constraints(st, dx, G, periodic=False):
    """Return (H_L2, M_L2 vector norm, max|rho|) using FD Ricci/momentum.
    H = R + K^2 - At_ij At^ij - 16 pi G rho (R from physical Ricci)."""
    chi, gt, K, At, Gam, alpha, beta, B, phi, Pi = unpack(st)
    ginv, _ = inv3(gt)
    gphys_inv = [chi * x for x in ginv]
    rho, Si, Sij, Str, Phi, _ = matter(st, dx, periodic)
    # Recompute Ricci scalar cheaply via the same machinery as rhs but
    # only the Ricci part: reuse rhs-independent computation by
    # rebuilding GamT/Rtilde/Rchi here (duplicated, diagnostic only).
    dgt = [[d(gt[k], ax, dx, periodic) for ax in range(3)] for k in range(6)]
    GamT = [[[None] * 3 for _ in range(3)] for __ in range(3)]
    for k in range(3):
        for i in range(3):
            for j in range(3):
                acc = np.zeros_like(chi)
                for l in range(3):
                    gil = ginv[PAIR_IDX[(min(k, l), max(k, l))]]
                    acc = acc + gil * (dgt[PAIR_IDX[(min(j, l), max(j, l))]][i]
                                       + dgt[PAIR_IDX[(min(i, l), max(i, l))]][j]
                                       - dgt[PAIR_IDX[(min(i, j), max(i, j))]][l])
                GamT[k][i][j] = 0.5 * acc
    Rsc = np.zeros_like(chi)
    for i in range(3):
        for j in range(3):
            Rij = np.zeros_like(chi)
            for k in range(3):
                Rij = Rij + d(GamT[k][i][j], k, dx, periodic) - d(GamT[k][i][k], j, dx, periodic)
                for l in range(3):
                    Rij = Rij + GamT[k][k][l] * GamT[l][i][j] - GamT[k][j][l] * GamT[l][i][k]
            gij = gphys_inv[PAIR_IDX[(min(i, j), max(i, j))]]
            Rsc = Rsc + gij * Rij
    # chi part of scalar (trace): R_chi = (1/chi)(Lap_chi ...) trace formula:
    dchi = [d(chi, ax, dx, periodic) for ax in range(3)]
    ddchi = [[dd(chi, i, j, dx, periodic) for j in range(3)] for i in range(3)]
    DtDt = [[ddchi[i][j] - sum(GamT[k][i][j] * dchi[k] for k in range(3))
             for j in range(3)] for i in range(3)]
    Lap_chi = sum(ginv[PAIR_IDX[(min(k, l), max(k, l))]] * DtDt[k][l]
                  for k in range(3) for l in range(3))
    gradchi2 = sum(ginv[PAIR_IDX[(min(m, n), max(m, n))]] * dchi[m] * dchi[n]
                   for m in range(3) for n in range(3))
    # trace of Rchi_ij: gamma^ij Rchi_ij = chi*gtilde^ij * [...]
    # = (1/2)(Lap_chi*? ) — compute directly: sum gphys_inv * Rchi_ij
    Rchi_tr = 0.0
    for k, (i, j) in enumerate(PAIRS):
        Rchi_ij = (0.5 / chi) * (DtDt[i][j] + gt[k] * Lap_chi) - (0.25 / chi**2) * (
            dchi[i] * dchi[j] + 3 * gt[k] * gradchi2)
        Rchi_tr = Rchi_tr + gphys_inv[k] * Rchi_ij
    Rsc = Rsc + Rchi_tr
    At_up = [[sum(ginv[PAIR_IDX[(min(i, k), max(i, k))]]
                   * ginv[PAIR_IDX[(min(j, l), max(j, l))]]
                   * At[PAIR_IDX[(min(k, l), max(k, l))]]
                   for k in range(3) for l in range(3)) for j in range(3)] for i in range(3)]
    At2 = sum(At[PAIR_IDX[(min(i, j), max(i, j))]] * At_up[i][j]
              for i in range(3) for j in range(3))
    H = Rsc + K**2 - At2 - 16 * np.pi * G * rho
    # momentum: M^i = d_j At^ij + GamT^i_jk At^jk - (3/(2chi)) At^ij d_j chi
    #               - (2/3) gtilde^ij d_j K - 8 pi G gtilde^ij S_j
    M = []
    for i in range(3):
        v = np.zeros_like(chi)
        for j in range(3):
            v = v + d(At_up[i][j], j, dx, periodic)
            for k_ in range(3):
                v = v + GamT[i][j][k_] * At_up[j][k_]
            v = v - (1.5 / chi) * At_up[i][j] * dchi[j]
            v = v - (2.0 / 3.0) * ginv[PAIR_IDX[(min(i, j), max(i, j))]] * d(K, j, dx, periodic)
            v = v - 8 * np.pi * G * ginv[PAIR_IDX[(min(i, j), max(i, j))]] * Si[j]
        M.append(v)
    # interior mask (drop 2 boundary layers)
    core = (slice(2, -2), slice(2, -2), slice(2, -2))
    Hc = H[core]; Mc = [m[core] for m in M]
    HL2 = float(np.sqrt(np.mean(Hc**2)))
    ML2 = float(np.sqrt(np.mean(sum(m**2 for m in Mc))))
    return HL2, ML2, float(np.max(np.abs(rho[core]))), Rsc


def gamma_constraint(st, dx, periodic=False):
    """L2 norm of Gam_evolved - Gam_rebuilt (the Gamma constraint).
    Gam_rebuilt^i = gt^{lm} GamT^i_{lm} from metric derivatives."""
    chi, gt, K, At, Gam, alpha, beta, B, phi, Pi = unpack(st)
    ginv, _ = inv3(gt)
    dgt = [[d(gt[k], ax, dx, periodic) for ax in range(3)] for k in range(6)]
    core = (slice(2, -2), slice(2, -2), slice(2, -2))
    vals = []
    for i in range(3):
        acc = np.zeros_like(chi)
        for l in range(3):
            for m in range(3):
                for k in range(3):
                    gik = ginv[PAIR_IDX[(min(i, k), max(i, k))]]
                    dl = dgt[PAIR_IDX[(min(m, k), max(m, k))]][l]
                    dm = dgt[PAIR_IDX[(min(l, k), max(l, k))]][m]
                    dk = dgt[PAIR_IDX[(min(l, m), max(l, m))]][k]
                    acc = acc + ginv[PAIR_IDX[(min(l, m), max(l, m))]] * 0.5 * gik * (dl + dm - dk)
        vals.append(Gam[i] - acc)
    return float(np.sqrt(np.mean(sum(v[core] ** 2 for v in vals)))), [float(np.max(np.abs(v[core]))) for v in vals]


def charge_energy(st, dx):
    """Q and flat-energy integral (diagnostics; Q uses sqrt(gamma))."""
    chi, gt, K, At, Gam, alpha, beta, B, phi, Pi = unpack(st)
    rho, Si, Sij, Str, Phi, _ = matter(st, dx, False)
    sq = chi ** (-1.5)
    Q = 2 * np.sum(sq * (phi[0] * Pi[1] - phi[1] * Pi[0])) * dx**3
    E = np.sum(sq * rho) * dx**3  # NOTE: volume element sqrt(gamma) d^3x
    # Step 7 flat E used plain d^3x with rho_flat; for G->0, chi=1, same.
    maxamp = float(np.max(np.sqrt(phi[0]**2 + phi[1]**2)))
    return float(Q), float(E), maxamp
