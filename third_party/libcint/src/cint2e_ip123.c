/*
 * (NABLA_i j|R12|k l), (i NABLA_j|R12|k l) and (i j|R12|NABLA_k l) from ONE pass
 * over the Rys quadrature: the nine components (i x,y,z; j x,y,z; k x,y,z) share
 * the roots, weights and the recursion that builds g, which int2e_ip1 called
 * three times (shell orders ijkl, jikl, klij) redoes every time.
 *
 * The fourth centre follows from translational invariance:
 * d/dl = -(d/di + d/dj + d/dk).
 *
 * Output layout (c2s applied per component, like every other 2e operator):
 *   out(i,j,k,l,c), c = 0..8:  0-2 = d/di (x,y,z), 3-5 = d/dj, 6-8 = d/dk.
 */
#include <stdlib.h>
#include <stdio.h>
#include "cint_bas.h"
#include "cart2sph.h"
#include "g1e.h"
#include "g2e.h"
#include "optimizer.h"
#include "cint1e.h"
#include "cint2e.h"
#include "misc.h"

#define IP123_NG {1, 1, 1, 0, 2, 1, 1, 9}

void CINTall_2e_optimizer_finit(CINTOpt **opt, FINT *ng, void (*finit)(),
                                FINT *atm, FINT natm, FINT *bas, FINT nbas, double *env);
void CINTg0_2e_ik2d4d(double *g, Rys2eT *bc, CINTEnvVars *envs);
void CINTg0_2e_kj2d4d(double *g, Rys2eT *bc, CINTEnvVars *envs);
void CINTg0_2e_il2d4d(double *g, Rys2eT *bc, CINTEnvVars *envs);
void CINTg0_2e_lj2d4d(double *g, Rys2eT *bc, CINTEnvVars *envs);

/* Rys root count. The g tensor has to reach i+1, j+1 and k+1 at the same time,
 * so CINTinit_int2e_EnvVars takes (L+3)/2+1 roots from the raised ceilings. But
 * every element the gout below reads, g(i+-1) x g x g and the same for j and k,
 * is a polynomial of degree L+1 only, for which (L+1)/2+1 roots are already exact
 * (the count int2e_ip1 uses). The extra root made every primitive quartet pay
 * for a bigger g and one more root in the gout. Entries of g that need the higher
 * order (the corner i+1 with j+1) are built but never read. */
static void init_ip123_envs(CINTEnvVars *envs, FINT *ng, FINT *shls,
                            FINT *atm, FINT natm, FINT *bas, FINT nbas, double *env)
{
        CINTinit_int2e_EnvVars(envs, ng, shls, atm, natm, bas, nbas, env);
        if (env[PTR_RANGE_OMEGA] != 0) {
                return;  // range-separated roots keep libcint's own count
        }
        FINT order = (envs->i_l + envs->j_l + envs->k_l + envs->l_l + 1) / 2 + 1;
        if (order >= envs->rys_order) {
                return;
        }
        envs->rys_order = order;
        envs->nrys_roots = order;
        FINT dli, dlj, dlk, dll;
        FINT ibase = envs->li_ceil > envs->lj_ceil;
        FINT kbase = envs->lk_ceil > envs->ll_ceil;
        if (kbase) {
                dlk = envs->lk_ceil + envs->ll_ceil + 1;
                dll = envs->ll_ceil + 1;
        } else {
                dlk = envs->lk_ceil + 1;
                dll = envs->lk_ceil + envs->ll_ceil + 1;
        }
        if (ibase) {
                dli = envs->li_ceil + envs->lj_ceil + 1;
                dlj = envs->lj_ceil + 1;
        } else {
                dli = envs->li_ceil + 1;
                dlj = envs->li_ceil + envs->lj_ceil + 1;
        }
        envs->g_stride_i = order;
        envs->g_stride_k = order * dli;
        envs->g_stride_l = order * dli * dlk;
        envs->g_stride_j = order * dli * dlk * dll;
        envs->g_size     = order * dli * dlk * dll * dlj;
        envs->g2d_klmax = kbase ? envs->g_stride_k : envs->g_stride_l;
        envs->g2d_ijmax = ibase ? envs->g_stride_i : envs->g_stride_j;
        /* the unrolled kernels are keyed on the raised ceilings and assume
         * libcint's root count: take the general recursion */
        if (kbase) {
                envs->f_g0_2d4d = ibase ? &CINTg0_2e_ik2d4d : &CINTg0_2e_kj2d4d;
        } else {
                envs->f_g0_2d4d = ibase ? &CINTg0_2e_il2d4d : &CINTg0_2e_lj2d4d;
        }
}

void CINTgout2e_int2e_ip123(double *gout,
double *g, FINT *idx, CINTEnvVars *envs, FINT gout_empty) {
        FINT nf = envs->nf;
        FINT nrys_roots = envs->nrys_roots;
        FINT ix, iy, iz, i, n;
        double *g0 = g;
        double *g1 = g0 + envs->g_size * 3;
        double *g2 = g1 + envs->g_size * 3;
        double *g3 = g2 + envs->g_size * 3;
        G2E_D_I(g1, g0, envs->i_l+0, envs->j_l+0, envs->k_l+0, envs->l_l);
        G2E_D_J(g2, g0, envs->i_l+0, envs->j_l+0, envs->k_l+0, envs->l_l);
        G2E_D_K(g3, g0, envs->i_l+0, envs->j_l+0, envs->k_l+0, envs->l_l);
        double s[9];
        for (n = 0; n < nf; n++) {
                ix = idx[0+n*3];
                iy = idx[1+n*3];
                iz = idx[2+n*3];
                for (i = 0; i < 9; i++) { s[i] = 0; }
                for (i = 0; i < nrys_roots; i++) {
                        /* the three pair products once per root: 12 multiplies instead of 18 */
                        double x0 = g0[ix+i], y0 = g0[iy+i], z0 = g0[iz+i];
                        double yz = y0 * z0, xz = x0 * z0, xy = x0 * y0;
                        s[0] += g1[ix+i] * yz;
                        s[1] += g1[iy+i] * xz;
                        s[2] += g1[iz+i] * xy;
                        s[3] += g2[ix+i] * yz;
                        s[4] += g2[iy+i] * xz;
                        s[5] += g2[iz+i] * xy;
                        s[6] += g3[ix+i] * yz;
                        s[7] += g3[iy+i] * xz;
                        s[8] += g3[iz+i] * xy;
                }
                if (gout_empty) {
                        for (i = 0; i < 9; i++) { gout[n*9+i] = s[i]; }
                } else {
                        for (i = 0; i < 9; i++) { gout[n*9+i] += s[i]; }
                }
        }
}

void int2e_ip123_optimizer(CINTOpt **opt, FINT *atm, FINT natm, FINT *bas, FINT nbas, double *env) {
        FINT ng[] = IP123_NG;
        if (getenv("ENGINE_IP123_LIBCINT_ROOTS")) {
                CINTall_2e_optimizer(opt, ng, atm, natm, bas, nbas, env);
                return;
        }
        CINTall_2e_optimizer_finit(opt, ng, &init_ip123_envs, atm, natm, bas, nbas, env);
}

CACHE_SIZE_T int2e_ip123_cart(double *out, FINT *dims, FINT *shls,
FINT *atm, FINT natm, FINT *bas, FINT nbas, double *env, CINTOpt *opt, double *cache) {
        FINT ng[] = IP123_NG;
        CINTEnvVars envs;
        if (getenv("ENGINE_IP123_LIBCINT_ROOTS")) {
                CINTinit_int2e_EnvVars(&envs, ng, shls, atm, natm, bas, nbas, env);
        } else {
                init_ip123_envs(&envs, ng, shls, atm, natm, bas, nbas, env);
        }
        envs.f_gout = &CINTgout2e_int2e_ip123;
        return CINT2e_drv(out, dims, &envs, opt, cache, &c2s_cart_2e1);
}

CACHE_SIZE_T int2e_ip123_sph(double *out, FINT *dims, FINT *shls,
FINT *atm, FINT natm, FINT *bas, FINT nbas, double *env, CINTOpt *opt, double *cache) {
        FINT ng[] = IP123_NG;
        CINTEnvVars envs;
        if (getenv("ENGINE_IP123_LIBCINT_ROOTS")) {
                CINTinit_int2e_EnvVars(&envs, ng, shls, atm, natm, bas, nbas, env);
        } else {
                init_ip123_envs(&envs, ng, shls, atm, natm, bas, nbas, env);
        }
        envs.f_gout = &CINTgout2e_int2e_ip123;
        return CINT2e_drv(out, dims, &envs, opt, cache, &c2s_sph_2e1);
}

/* Fortran entry points, same convention as ALL_CINT_FORTRAN_ (hidden trailing
 * underscore, every argument by reference, the optimizer as an integer(8)). */
FINT cint2e_ip123_sph_(double *out, FINT *shls, FINT *atm, FINT *natm,
                       FINT *bas, FINT *nbas, double *env, size_t optptr_as_integer8) {
        CINTOpt **opt = (CINTOpt **)optptr_as_integer8;
        return int2e_ip123_sph(out, NULL, shls, atm, *natm, bas, *nbas, env, *opt, NULL);
}
void cint2e_ip123_sph_optimizer_(size_t optptr_as_integer8, FINT *atm, FINT *natm,
                                 FINT *bas, FINT *nbas, double *env) {
        CINTOpt **opt = (CINTOpt **)optptr_as_integer8;
        int2e_ip123_optimizer(opt, atm, *natm, bas, *nbas, env);
}
FINT cint2e_ip123_cart_(double *out, FINT *shls, FINT *atm, FINT *natm,
                        FINT *bas, FINT *nbas, double *env, size_t optptr_as_integer8) {
        CINTOpt **opt = (CINTOpt **)optptr_as_integer8;
        return int2e_ip123_cart(out, NULL, shls, atm, *natm, bas, *nbas, env, *opt, NULL);
}
void cint2e_ip123_cart_optimizer_(size_t optptr_as_integer8, FINT *atm, FINT *natm,
                                  FINT *bas, FINT *nbas, double *env) {
        CINTOpt **opt = (CINTOpt **)optptr_as_integer8;
        int2e_ip123_optimizer(opt, atm, *natm, bas, *nbas, env);
}

/* ------------------------------------------------------------------------
 * Density-contracted gradient of one shell quartet.
 *
 * The force needs sum_n Gamma_r(n) d(ij|kl)_n / dR_r for the four centres r,
 * not the nf x 9 derivative integrals themselves. Gamma_r is the role's
 * combined (Coulomb + exchange) density factor, given per spherical (or, in a
 * Cartesian basis, Cartesian) function quartet and transformed here once per
 * quartet to the Cartesian functions the Rys gout works in. The contraction
 * then happens inside the primitive loop: no nf x 9 output per primitive
 * quartet, no c2s of nine components, no caller-side contraction.
 *
 * Roles: 1 = d/dR_i with Gamma_1, 2 = d/dR_j with Gamma_2, 3 = d/dR_k with
 * Gamma_3, 4 = d/dR_l = -(d/dR_i + d/dR_j + d/dR_k) with Gamma_4.
 *
 * acc[3*(r-1)+c] (r = 1..4, c = x,y,z) receives the result.
 * gam: (di,dj,dk,dl,4), column-major, in the basis the caller works in.
 * Returns 0, or -1 when a shell is generally contracted (the caller then uses
 * int2e_ip123 and contracts itself).
 * ------------------------------------------------------------------------ */
FINT CINT2e_1111_loop(double *gctr, CINTEnvVars *envs, double *cache, FINT *empty);
double *CINTc2s_coeff_table(FINT l);

static __thread double *tl_gam = NULL;
static __thread double tl_acc[12];

static void CINTgout2e_int2e_ip123_dens(double *gout,
double *g, FINT *idx, CINTEnvVars *envs, FINT gout_empty) {
        FINT nf = envs->nf;
        FINT nrys_roots = envs->nrys_roots;
        FINT ix, iy, iz, i, n;
        double *g0 = g;
        double *g1 = g0 + envs->g_size * 3;
        double *g2 = g1 + envs->g_size * 3;
        double *g3 = g2 + envs->g_size * 3;
        G2E_D_I(g1, g0, envs->i_l+0, envs->j_l+0, envs->k_l+0, envs->l_l);
        G2E_D_J(g2, g0, envs->i_l+0, envs->j_l+0, envs->k_l+0, envs->l_l);
        G2E_D_K(g3, g0, envs->i_l+0, envs->j_l+0, envs->k_l+0, envs->l_l);
        double *G1 = tl_gam, *G2 = G1 + nf, *G3 = G2 + nf, *G4 = G3 + nf;
        double a[12] = {0};
        for (n = 0; n < nf; n++) {
                ix = idx[0+n*3];
                iy = idx[1+n*3];
                iz = idx[2+n*3];
                double s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0, s5 = 0, s6 = 0, s7 = 0, s8 = 0;
                for (i = 0; i < nrys_roots; i++) {
                        double x0 = g0[ix+i], y0 = g0[iy+i], z0 = g0[iz+i];
                        double yz = y0 * z0, xz = x0 * z0, xy = x0 * y0;
                        s0 += g1[ix+i] * yz; s1 += g1[iy+i] * xz; s2 += g1[iz+i] * xy;
                        s3 += g2[ix+i] * yz; s4 += g2[iy+i] * xz; s5 += g2[iz+i] * xy;
                        s6 += g3[ix+i] * yz; s7 += g3[iy+i] * xz; s8 += g3[iz+i] * xy;
                }
                double w1 = G1[n], w2 = G2[n], w3 = G3[n], w4 = G4[n];
                a[0] += w1 * s0; a[1] += w1 * s1; a[2] += w1 * s2;
                a[3] += w2 * s3; a[4] += w2 * s4; a[5] += w2 * s5;
                a[6] += w3 * s6; a[7] += w3 * s7; a[8] += w3 * s8;
                a[9]  -= w4 * (s0 + s3 + s6);
                a[10] -= w4 * (s1 + s4 + s7);
                a[11] -= w4 * (s2 + s5 + s8);
        }
        for (i = 0; i < 12; i++) { tl_acc[i] += a[i]; }
}

/* out(.., a, ..) = sum_m c[a + nc*m] in(.., m, ..) along one axis */
static void s2c_axis(double *out, const double *in, FINT inner, FINT ns, FINT nc, FINT outer, const double *c)
{
        FINT o, a, m, p;
        for (o = 0; o < outer; o++) {
                for (a = 0; a < nc; a++) {
                        double *po = out + inner * (a + nc * o);
                        for (p = 0; p < inner; p++) { po[p] = 0; }
                        for (m = 0; m < ns; m++) {
                                double cc = c[a + nc * m];
                                if (cc == 0) continue;
                                const double *pi = in + inner * (m + ns * o);
                                for (p = 0; p < inner; p++) { po[p] += cc * pi[p]; }
                        }
                }
        }
}

static __thread double *tl_buf = NULL;
static __thread size_t tl_buf_size = 0;
static double *tl_get(size_t n)
{
        if (n > tl_buf_size) {
                free(tl_buf);
                tl_buf_size = n + n / 4 + 4096;
                tl_buf = malloc(sizeof(double) * tl_buf_size);
        }
        return tl_buf;
}

static FINT ip123_grad(double *acc, double *gam, FINT *shls, FINT *atm, FINT natm,
                       FINT *bas, FINT nbas, double *env, CINTOpt *opt, FINT sph)
{
        if (opt == NULL) {
                return -1;
        }
        FINT ng[] = IP123_NG;
        CINTEnvVars envs;
        init_ip123_envs(&envs, ng, shls, atm, natm, bas, nbas, env);
        if (envs.x_ctr[0] != 1 || envs.x_ctr[1] != 1 || envs.x_ctr[2] != 1 || envs.x_ctr[3] != 1) {
                return -1;
        }
        envs.f_gout = &CINTgout2e_int2e_ip123_dens;
        envs.opt = opt;
        FINT l[4] = {envs.i_l, envs.j_l, envs.k_l, envs.l_l};
        FINT nc[4] = {envs.nfi, envs.nfj, envs.nfk, envs.nfl};
        FINT ns[4];
        FINT k, r;
        for (k = 0; k < 4; k++) { ns[k] = sph ? 2*l[k]+1 : nc[k]; }
        size_t nf = envs.nf;
        size_t nsph = (size_t)ns[0] * ns[1] * ns[2] * ns[3];
        size_t nmax = nf > nsph ? nf : nsph;
        size_t leng = envs.g_size * 3 * ((1 << envs.gbits) + 1);
        size_t len0 = nf * 9;
        /* the loop may also place pair data (when the optimizer has none for a pair) and the g index in the cache */
        size_t npd = (size_t)bas[NPRIM_OF+BAS_SLOTS*shls[0]] * bas[NPRIM_OF+BAS_SLOTS*shls[1]]
                   + (size_t)bas[NPRIM_OF+BAS_SLOTS*shls[2]] * bas[NPRIM_OF+BAS_SLOTS*shls[3]];
        size_t need = 4 * nf + 2 * nmax + nf * 9 + leng + len0 + npd * 8 + nf * 3 + 1024;
        double *buf = tl_get(need);
        double *gcart = buf;               /* 4 x nf */
        double *t1 = gcart + 4 * nf;       /* nmax */
        double *t2 = t1 + nmax;            /* nmax */
        double *gctr = t2 + nmax;          /* nf x 9 (the loop's final transpose) */
        double *cache = gctr + nf * 9;
        for (r = 0; r < 4; r++) {
                double *src = gam + nsph * r;
                double *dst = gcart + nf * r;
                /* sph -> cart along each axis in turn (Cartesian basis, s and p: the table is the identity, the
                 * s/p factors live in CINTcommon_fac_sp): dims (d0,d1,d2,d3) start at ns and end at nc */
                FINT d[4] = {ns[0], ns[1], ns[2], ns[3]};
                const double *in = src;
                double *bufs[2] = {t1, t2};
                FINT which = 0;
                for (k = 0; k < 4; k++) {
                        if (!sph || l[k] < 2) continue;
                        FINT inner = 1, outer = 1, q;
                        for (q = 0; q < k; q++) inner *= d[q];
                        for (q = k+1; q < 4; q++) outer *= d[q];
                        double *out = bufs[which];
                        s2c_axis(out, in, inner, d[k], nc[k], outer, CINTc2s_coeff_table(l[k]));
                        d[k] = nc[k];
                        in = out;
                        which ^= 1;
                }
                /* the 2e gout orders the Cartesian functions (i,k,l,j), j slowest (see c2s_sph_2e1/c2s_cart_2e1,
                 * which transform back to (i,j,k,l)): reorder from the caller's (i,j,k,l) */
                FINT ii, jj, kk, ll;
                FINT ni = nc[0], nj = nc[1], nk = nc[2], nl = nc[3];
                for (jj = 0; jj < nj; jj++)
                for (ll = 0; ll < nl; ll++)
                for (kk = 0; kk < nk; kk++)
                for (ii = 0; ii < ni; ii++) {
                        dst[ii + ni*(kk + nk*(ll + nl*jj))] = in[ii + ni*(jj + nj*(kk + nk*ll))];
                }
        }
        tl_gam = gcart;
        for (k = 0; k < 12; k++) { tl_acc[k] = 0; }
        FINT empty = 1;
        CINT2e_1111_loop(gctr, &envs, cache, &empty);
        for (k = 0; k < 12; k++) { acc[k] = tl_acc[k]; }
        return 0;
}

FINT int2e_ip123_grad_sph(double *acc, double *gam, FINT *shls, FINT *atm, FINT natm,
                          FINT *bas, FINT nbas, double *env, CINTOpt *opt)
{
        return ip123_grad(acc, gam, shls, atm, natm, bas, nbas, env, opt, 1);
}
FINT int2e_ip123_grad_cart(double *acc, double *gam, FINT *shls, FINT *atm, FINT natm,
                           FINT *bas, FINT nbas, double *env, CINTOpt *opt)
{
        return ip123_grad(acc, gam, shls, atm, natm, bas, nbas, env, opt, 0);
}
FINT cint2e_ip123_grad_sph_(double *acc, double *gam, FINT *shls, FINT *atm, FINT *natm,
                            FINT *bas, FINT *nbas, double *env, size_t optptr_as_integer8)
{
        CINTOpt **opt = (CINTOpt **)optptr_as_integer8;
        return ip123_grad(acc, gam, shls, atm, *natm, bas, *nbas, env, *opt, 1);
}
FINT cint2e_ip123_grad_cart_(double *acc, double *gam, FINT *shls, FINT *atm, FINT *natm,
                             FINT *bas, FINT *nbas, double *env, size_t optptr_as_integer8)
{
        CINTOpt **opt = (CINTOpt **)optptr_as_integer8;
        return ip123_grad(acc, gam, shls, atm, *natm, bas, *nbas, env, *opt, 0);
}
