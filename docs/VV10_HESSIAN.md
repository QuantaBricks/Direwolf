# VV10 analytic Hessian

Code: `src/xc/mod_vv10_hess.f90` (assembly), `src/xc/mod_vv10_pair.f90` (pair kernels).
Closed and open shell: VV10 depends on the total density only, so the open-shell
response takes both spins' occupied columns side by side.

## Energy and variables

Per NLC grid point i: weight `w`, total density `rho`, `sigma = |grad rho|^2`, position `r`.

    q = w rho,  ka = b (3 pi/2) (rho/9pi)^(1/6),  om = sqrt(C sigma^2/rho^4 + 4 pi rho/3)
    E = beta sum_i q_i + 1/2 sum_ij q_i q_j Phi_ij
    Phi = -3/2 / (g h (g+h)),  g = om_i s + ka_i,  h = om_j s + ka_j,  s = |r_i - r_j|^2

The points move with their atoms and the Becke weights are differentiated.

First derivatives, with A = sum_j q_j Phi, U = sum_j q_j Phi_g, W = sum_j q_j s Phi_g,
V = sum_j 2 q_j Phi_s (r_i - r_j):

    E_w = rho (beta + A)
    E_rho = w f_rho,    f_rho = beta + A + rho (ka_rho U + om_rho W)
    E_sigma = w f_sig,  f_sig = rho om_sigma W
    E_r = q V

## Second derivatives at fixed density matrix

    E^xy =  sum_i [ E_w w^xy + E_rho rho^xy + E_sigma sigma^xy ]
          + sum_i [ w^x (E_w)^y + rho^x (E_rho)^y + sigma^x (E_sigma)^y ]   (ZHZ + ZHR)
          + transpose of the moving-point part of the line above            (RHZ)
          + pair sum over points of different atoms                         (RHR)

* Local terms: AO derivatives to third order (`xc_blk_ao3`, contracted with grad rho).
  A derivative with respect to the point's own atom is minus the sum over the other atoms.
* `(E_w)^y, (E_rho)^y, (E_sigma)^y` need A, U, W to first order for all 3N coordinates:
  `[A,U,W]_i^y = sum_j K3_ij [q_j^y, q_j ka_j^y, q_j om_j^y]` plus the local terms
  (UU, UW, WW = sum_j q_j {1, s, s^2} Phi_gg) and the moving points.
* RHR: `-sum_{i in A, j in B} q_i q_j [4 Phi_ss r r^T + 2 Phi_s 1]`, A /= B; A = B from translation.

The same first-order A, U, W give dF/dR C_occ for the CPSCF right-hand side.

## Response kernel

For a trial density the nonlocal part is compressed from three channels to two,
because rho ka_rho = ka/6: inputs `(w rho^t, q om^t)`,

    K11 = Phi + ka_j/6 Phi_h + ka_i/6 Phi_g + ka_i ka_j/36 Phi_gh
    K12 = s (Phi_h + ka_i/6 Phi_gh),  K21 = s (Phi_g + ka_j/6 Phi_gh),  K22 = s^2 Phi_gh

and the local part is an ordinary GGA kernel (`frr, frs, fss`).

## Speed

* One kernel block times all trial vectors (sgemm); sums over blocks in double precision.
* Points sorted into spatially compact chunks of one atom; the smallest |w rho| points,
  up to 1e-7 of the total charge, are dropped.
* From 12000 points on: interpolative decomposition of each block of <= 400 points (sampled
  rows, pivoted Cholesky of the Gram matrix; tolerance 1e-4 response, 1e-5 right-hand side).
  The kernel acts between the selected pairs only. Built once per Hessian, reused by every
  CPSCF iteration. Smaller systems use the plain blocks.

## Checks

`ENGINE_VV10_HESS_TEST=1` compares VV10 alone, at the fixed converged density, with four-point
differences of its own energy, gradient, F C and potential. `=time` prints stage timings and
the error of the low-rank form. Both stop after the test.
