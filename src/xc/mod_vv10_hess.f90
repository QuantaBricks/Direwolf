! Copyright (c) 2026 QuantaBricks
! SPDX-License-Identifier: AGPL-3.0-or-later

! Analytic second derivatives of the VV10 nonlocal correlation energy,

module mod_vv10_hess
use MOL_info
use mod_xc_hess, only: build_shell_tables, xc_blk_shells, xc_blk_ao, xc_blk_ao3, xc_blk_compress, nsh, nbf, bf_atom
use mod_vv10, only: vv10_params, vv10_nlc_grid_build, vv10_nlc_radial, vv10_nlc_angular, vv10_rcut_val
use mod_vv10_pair, only: v10_block_sums, v10_block_sums4, v10_block_k2, v10_block_k3, v10_sel
use omp_lib
implicit none
INCLUDE 'parameter.h'
private
public :: vv10h_setup, vv10h_direct, vv10h_response, vv10h_clear, vv10h_selftest, vv10h_timing, vv10h_wanted, split_box

integer,parameter :: NB = 128
integer,parameter :: rk = 4
real(8),save,public :: vv10h_rhocut = -1.0d0
real(8),allocatable,save,public :: vv10h_d2E(:,:,:,:)
real(8),parameter :: QCUT = 1.0d-14
real(8),save :: qrel = 1.0d-7
real(8),save :: vthr = 1.0d-5
real(8),save :: vthr2 = 1.0d-8

integer,save :: ng = 0, nch = 0
logical,save :: vh_dev = .false.
real(8),save :: beta = 0.0d0
real(8),allocatable,save :: cx(:,:), cw(:), q(:), rho(:), gam(:,:), sig(:), om(:), ka(:)
real(8),allocatable,save :: kr(:), krr(:), wr_(:), ws_(:), wrr(:), wrs(:), wss(:)
real(8),allocatable,save :: A0_(:), U0(:), W0_(:), UU(:), UW(:), WW(:), V0(:,:)
real(8),allocatable,save :: fr(:), fs(:), frr(:), frs(:), fss(:)
real(4),allocatable,save :: gsav(:,:,:,:)
real(8),allocatable,save :: gtot(:,:,:)
real(8),allocatable,save :: hrr(:,:,:,:)
integer,allocatable,save :: own(:), c0(:), cn(:), cown(:)
real(8),allocatable,save :: ccen(:,:), crad(:)
real(4),allocatable,save :: xs(:,:), os(:), ks(:)

integer,parameter :: NBK = 400
integer,parameter :: NROW = 600
integer,parameter :: ID_MIN = 12000
real(8),parameter :: TOL_RESP = 1.0d-4, TOL_RHS = 1.0d-5
real(8),save,public :: vv10h_tol_resp = TOL_RESP, vv10h_tol_rhs = TOL_RHS
type :: idblk_t
   integer :: p0 = 0, np = 0, r = 0, s0 = 0
   integer :: sc(4) = 0
   integer,allocatable :: ip(:), ich(:)
   real(4),allocatable :: T(:,:), x(:,:), o(:), k(:)
   real(8) :: cen(3), rad
end type idblk_t
type :: idset_t
   integer :: nch = 0, nb = 0, rtot = 0
   logical :: dev = .false.
   integer,allocatable :: cb(:)
   type(idblk_t),allocatable :: b(:)
end type idset_t
type(idset_t),save :: idr

type :: chunk_t
   integer :: ng, ns, nl, o, i0
   integer,allocatable :: gidx(:), ar0(:), ar1(:), latom(:)
   real(4),allocatable :: L2(:,:), X1(:,:,:), G2(:,:,:), BX(:,:), Col(:,:), psi(:,:), dpsi(:,:,:), phi(:,:), QC(:,:,:)
   real(8),allocatable :: gd(:,:,:,:)
end type chunk_t
type :: rchunk_t
   integer :: ng, ns, i0
   integer,allocatable :: gidx(:)
   real(4),allocatable :: X0(:,:), X1(:,:,:), Po(:,:), dPo(:,:,:)
end type rchunk_t

interface
   subroutine gridgen_nlc(nrad, nsph, npts, coor_out, weight_out, coor_in, per_atom_period_scale, intacc_eps)
   integer,intent(in) :: nrad, nsph
   integer,intent(out) :: npts
   real(8),allocatable,intent(out) :: coor_out(:,:), weight_out(:)
   real(8),optional,intent(in) :: coor_in(3,*)
   logical,optional,intent(in) :: per_atom_period_scale
   real(8),optional,intent(in) :: intacc_eps
   end subroutine gridgen_nlc
   subroutine vv10_nlc_weight_gradient(np, coor, atom_of, nper, rho, eps, wquad, beta_v, gv_wt, dwdr_out, treutler_aij)
   integer,intent(in) :: np, nper
   real(8),intent(in) :: coor(3,np)
   integer,intent(in) :: atom_of(np)
   real(8),intent(in) :: rho(np), eps(np), wquad(np), beta_v
   real(8),intent(out) :: gv_wt(*)
   real(8),optional,intent(out) :: dwdr_out(*)
   logical,optional,intent(in) :: treutler_aij
   end subroutine vv10_nlc_weight_gradient
   subroutine vv10_nlc_weight_hessian(np, coor, atom_of, wquad, fct, hess_out)
   integer,intent(in) :: np
   real(8),intent(in) :: coor(3,np)
   integer,intent(in) :: atom_of(np)
   real(8),intent(in) :: wquad(np), fct(np)
   real(8),intent(out) :: hess_out(*)
   end subroutine vv10_nlc_weight_hessian
   subroutine openblas_set_num_threads(num_threads) bind(c, name="openblas_set_num_threads")
   use iso_c_binding, only: c_int
   integer(c_int),value :: num_threads
   end subroutine openblas_set_num_threads
end interface

contains

logical function vv10h_wanted()
use mod_xc, only: xc_uses_vv10
use mod_vv10, only: engine_vv10_nonself
vv10h_wanted = xc_uses_vv10() .and. .not. engine_vv10_nonself
end function vv10h_wanted

subroutine vv10h_clear()
vh_dev = .false.
idr%dev = .false.
if (allocated(cx)) deallocate(cx, cw, q, rho, gam, sig, om, ka, own)
if (allocated(kr)) deallocate(kr, krr, wr_, ws_, wrr, wrs, wss)
if (allocated(A0_)) deallocate(A0_, U0, W0_, UU, UW, WW, V0, fr, fs, frr, frs, fss, hrr)
if (allocated(c0)) deallocate(c0, cn, cown, ccen, crad)
if (allocated(xs)) deallocate(xs, os, ks)
if (allocated(gsav)) deallocate(gsav)
if (allocated(gtot)) deallocate(gtot)
if (allocated(idr%b)) deallocate(idr%b, idr%cb)
idr%nb = 0
ng = 0 ; nch = 0
end subroutine vv10h_clear

recursive subroutine split_box(c, idx, i0, i1, nc, st, en)
real(8),intent(in) :: c(3,*)
integer,intent(inout) :: idx(:), nc, st(:), en(:)
integer,intent(in) :: i0, i1
integer :: d, m
real(8) :: lo(3), hi(3)
if (i1 .lt. i0) return
if (i1 - i0 + 1 .le. NB) then
   nc = nc + 1
   st(nc) = i0 ; en(nc) = i1
   return
endif
lo = 1.0d30 ; hi = -1.0d30
do m = i0,i1
   lo = min(lo, c(:,idx(m))) ; hi = max(hi, c(:,idx(m)))
enddo
d = maxloc(hi-lo, 1)
call sort_idx(c, d, idx, i0, i1)
m = (i0+i1)/2
call split_box(c, idx, i0, m, nc, st, en)
call split_box(c, idx, m+1, i1, nc, st, en)
end subroutine split_box

recursive subroutine sort_idx(c, d, idx, l0, r0)
real(8),intent(in) :: c(3,*)
integer,intent(in) :: d, l0, r0
integer,intent(inout) :: idx(:)
integer :: i, j, t
real(8) :: p
i = l0 ; j = r0
p = c(d,idx((l0+r0)/2))
do
   do while (c(d,idx(i)) .lt. p)
      i = i + 1
   enddo
   do while (c(d,idx(j)) .gt. p)
      j = j - 1
   enddo
   if (i .le. j) then
      t = idx(i) ; idx(i) = idx(j) ; idx(j) = t
      i = i + 1 ; j = j - 1
   endif
   if (i .gt. j) exit
enddo
if (l0 .lt. j) call sort_idx(c, d, idx, l0, j)
if (i .lt. r0) call sort_idx(c, d, idx, i, r0)
end subroutine sort_idx

subroutine vv10h_setup(nC, P, fresh, nr, na)
integer,intent(in) :: nC
real(8),intent(in) :: P(nC,nC)
logical,intent(in) :: fresh
integer,intent(in),optional :: nr, na
real(8),allocatable :: gc(:,:), gw(:), r_(:), g_(:,:)
integer,allocatable :: idx(:), st(:), en(:), keep(:)
integer :: np, a, i, k, nper, n, ic, m, nk
real(8) :: b, C, rc, pi, u, ur, us, urr, urs, uss, rh, sg

call vv10h_clear()
call build_shell_tables()
call vv10_params(b, C, beta, rc)
if (vv10h_rhocut .gt. 0.0d0) rc = vv10h_rhocut
if (present(nr)) then
   call gridgen_nlc(nr, na, np, gc, gw)
else if (fresh) then
   call gridgen_nlc(vv10_nlc_radial(), vv10_nlc_angular(), np, gc, gw)
else
   call vv10_nlc_grid_build(np, gc, gw)
endif
nper = np/natoms
allocate(idx(np), st(np), en(np))
nch = 0 ; n = 0
do a = 1,natoms
   i = n
   do k = (a-1)*nper+1, a*nper
      if (abs(gw(k)) .lt. 1.0d-16) cycle
      n = n + 1
      idx(n) = k
   enddo
   call split_box(gc, idx, i+1, n, nch, st, en)
enddo
allocate(r_(n), g_(3,n), keep(n))
!$omp parallel default(shared) private(ic)
block
   real(8),allocatable :: X0(:,:), X1(:,:,:), Pl(:,:), D(:,:), cc(:,:)
   integer,allocatable :: gidx(:), sl(:)
   integer :: m1, ns, nsl, kk, mm, ii
   allocate(gidx(nbf), sl(nsh), cc(3,NB))
   !$omp do schedule(dynamic)
   do ic = 1,nch
      m1 = en(ic) - st(ic) + 1
      do kk = 1,m1
         cc(:,kk) = gc(:,idx(st(ic)+kk-1))
      enddo
      r_(st(ic):en(ic)) = 0.0d0 ; g_(:,st(ic):en(ic)) = 0.0d0
      call xc_blk_shells(m1, cc, ns, gidx, nsl, sl)
      if (ns .eq. 0) cycle
      allocate(X0(ns,m1), X1(ns,3,m1), Pl(ns,ns), D(ns,m1))
      call xc_blk_ao(m1, cc, ns, nsl, sl, X0, X1)
      do mm = 1,ns
         Pl(:,mm) = P(gidx(1:ns),gidx(mm))
      enddo
      call dgemm('N','N',ns,m1,ns,1.0d0,Pl,ns,X0,ns,0.0d0,D,ns)
      do kk = 1,m1
         ii = st(ic)+kk-1
         r_(ii) = dot_product(X0(:,kk), D(:,kk))
         do mm = 1,3
            g_(mm,ii) = 2.0d0*dot_product(X1(:,mm,kk), D(:,kk))
         enddo
      enddo
      deallocate(X0, X1, Pl, D)
   enddo
   !$omp end do
end block
!$omp end parallel
nk = 0
allocate(c0(nch), cn(nch), cown(nch), ccen(3,nch), crad(nch))
m = 0
do ic = 1,nch
   k = nk
   do i = st(ic),en(ic)
      if (r_(i) .le. rc .or. abs(gw(idx(i)))*r_(i) .lt. QCUT) cycle
      nk = nk + 1
      keep(nk) = i
   enddo
   if (nk .eq. k) cycle
   m = m + 1
   c0(m) = k ; cn(m) = nk - k
   cown(m) = (idx(st(ic))-1)/nper + 1
enddo
nch = m ; ng = nk
call drop_small(gw, idx, r_, keep)
allocate(cx(3,ng), cw(ng), q(ng), rho(ng), gam(3,ng), sig(ng), om(ng), ka(ng), own(ng))
allocate(kr(ng), krr(ng), wr_(ng), ws_(ng), wrr(ng), wrs(ng), wss(ng))
allocate(A0_(ng), U0(ng), W0_(ng), UU(ng), UW(ng), WW(ng), V0(3,ng), fr(ng), fs(ng), frr(ng), frs(ng), fss(ng))
allocate(xs(ng,3), os(ng), ks(ng), hrr(3,3,natoms,natoms))
pi = 4.0d0*atan(1.0d0)
do i = 1,ng
   k = idx(keep(i))
   cx(:,i) = gc(:,k) ; cw(i) = gw(k) ; rho(i) = r_(keep(i)) ; gam(:,i) = g_(:,keep(i))
   own(i) = (k-1)/nper + 1
   rh = rho(i) ; sg = sum(gam(:,i)**2) ; sig(i) = sg
   q(i) = cw(i)*rh
   u   = C*sg*sg/rh**4 + 4.0d0*pi*rh/3.0d0
   ur  = -4.0d0*C*sg*sg/rh**5 + 4.0d0*pi/3.0d0
   us  = 2.0d0*C*sg/rh**4
   urr = 20.0d0*C*sg*sg/rh**6
   urs = -8.0d0*C*sg/rh**5
   uss = 2.0d0*C/rh**4
   om(i) = sqrt(u)
   wr_(i) = ur/(2.0d0*om(i)) ; ws_(i) = us/(2.0d0*om(i))
   wrr(i) = urr/(2.0d0*om(i)) - ur*ur/(4.0d0*om(i)**3)
   wrs(i) = urs/(2.0d0*om(i)) - ur*us/(4.0d0*om(i)**3)
   wss(i) = uss/(2.0d0*om(i)) - us*us/(4.0d0*om(i)**3)
   ka(i) = b*1.5d0*pi*(rh/(9.0d0*pi))**(1.0d0/6.0d0)
   kr(i) = ka(i)/(6.0d0*rh)
   krr(i) = -5.0d0*ka(i)/(36.0d0*rh*rh)
   xs(i,:) = real(cx(:,i),4) ; os(i) = real(om(i),4) ; ks(i) = real(ka(i),4)
enddo
do ic = 1,nch
   ccen(:,ic) = 0.0d0
   do i = c0(ic)+1, c0(ic)+cn(ic)
      ccen(:,ic) = ccen(:,ic) + cx(:,i)
   enddo
   ccen(:,ic) = ccen(:,ic)/dble(cn(ic))
   crad(ic) = 0.0d0
   do i = c0(ic)+1, c0(ic)+cn(ic)
      crad(ic) = max(crad(ic), sqrt(sum((cx(:,i)-ccen(:,ic))**2)))
   enddo
enddo
call pair_sums()
end subroutine vv10h_setup

logical function far(ic, jc)
integer,intent(in) :: ic, jc
far = sqrt(sum((ccen(:,ic)-ccen(:,jc))**2)) - crad(ic) - crad(jc) .gt. vv10_rcut_val()
end function far

subroutine drop_small(gw, idx, r_, keep)
real(8),intent(in) :: gw(*), r_(*)
integer,intent(in) :: idx(*)
integer,intent(inout) :: keep(*)
real(8),allocatable :: a(:)
integer,allocatable :: ord(:)
real(8) :: tot, s, t
integer :: i, ic, k, n, m
if (qrel .le. 0.0d0 .or. ng .eq. 0) return
allocate(a(ng), ord(ng))
tot = 0.0d0
do i = 1,ng
   a(i) = abs(gw(idx(keep(i))))*r_(keep(i))
   ord(i) = i
   tot = tot + a(i)
enddo
call sort_val(a, ord, 1, ng)
s = 0.0d0 ; t = 0.0d0
do i = 1,ng
   s = s + a(ord(i))
   if (s .gt. qrel*tot) exit
   t = a(ord(i))
enddo
k = 0 ; m = 0
do ic = 1,nch
   n = k
   do i = c0(ic)+1, c0(ic)+cn(ic)
      if (a(i) .le. t) cycle
      k = k + 1
      keep(k) = keep(i)
   enddo
   if (k .eq. n) cycle
   m = m + 1
   c0(m) = n ; cn(m) = k - n ; cown(m) = cown(ic)
enddo
nch = m ; ng = k
deallocate(a, ord)
end subroutine drop_small

recursive subroutine sort_val(a, idx, l0, r0)
real(8),intent(in) :: a(:)
integer,intent(in) :: l0, r0
integer,intent(inout) :: idx(:)
integer :: i, j, t
real(8) :: p
i = l0 ; j = r0
p = a(idx((l0+r0)/2))
do
   do while (a(idx(i)) .lt. p)
      i = i + 1
   enddo
   do while (a(idx(j)) .gt. p)
      j = j - 1
   enddo
   if (i .le. j) then
      t = idx(i) ; idx(i) = idx(j) ; idx(j) = t
      i = i + 1 ; j = j - 1
   endif
   if (i .gt. j) exit
enddo
if (l0 .lt. j) call sort_val(a, idx, l0, j)
if (i .lt. r0) call sort_val(a, idx, i, r0)
end subroutine sort_val

subroutine pair_sums()
real(8),allocatable :: rrc(:,:,:), xj(:,:)
integer :: ic, a, b, i
logical :: keepg, done
allocate(rrc(6,natoms,nch), xj(ng,3))
do i = 1,ng
   xj(i,:) = cx(:,i)
enddo
rrc = 0.0d0
allocate(gtot(ng,3,3))
keepg = dble(ng)*36.0d0*dble(natoms) .le. 0.5d9
if (keepg) then
   allocate(gsav(ng,3,3,natoms))
   !$omp parallel do schedule(static) private(a)
   do a = 1,natoms
      gsav(:,:,:,a) = 0.0
   enddo
   !$omp end parallel do
endif
done = .false.
if (.not. done) then
!$omp parallel do schedule(dynamic) default(shared) private(ic)
do ic = 1,nch
   block
      real(8) :: ac(NB,6), ge(NB,3,3), gj(NB,3,3)
      integer :: jc, i0, j0, ni, nj, kk
      i0 = c0(ic) ; ni = cn(ic)
      ac(1:ni,:) = 0.0d0 ; ge(1:ni,:,:) = 0.0d0 ; gj(1:ni,:,:) = 0.0d0
      do jc = 1,nch
         if (.not. far(ic,jc)) then
            j0 = c0(jc) ; nj = cn(jc)
            call sums_blk(ni, i0, nj, j0, xj, ac, gj, rrc(1,cown(jc),ic))
         endif
         if (jc .eq. nch) then
            kk = 0
         else
            kk = cown(jc+1)
         endif
         if (kk .ne. cown(jc)) then
            ge(1:ni,:,:) = ge(1:ni,:,:) + gj(1:ni,:,:)
            if (keepg) gsav(i0+1:i0+ni,:,:,cown(jc)) = real(gj(1:ni,:,:),4)
            gj(1:ni,:,:) = 0.0d0
         endif
      enddo
      gtot(i0+1:i0+ni,:,:) = ge(1:ni,:,:)
      do kk = 1,ni
         A0_(i0+kk) = ac(kk,1) ; U0(i0+kk) = ac(kk,2) ; W0_(i0+kk) = ac(kk,3)
         UU(i0+kk) = ac(kk,4) ; UW(i0+kk) = ac(kk,5) ; WW(i0+kk) = ac(kk,6)
         V0(:,i0+kk) = ge(kk,:,1)
      enddo
   end block
enddo
!$omp end parallel do
hrr = 0.0d0
do ic = 1,nch
   a = cown(ic)
   do b = 1,natoms
      if (b .eq. a) cycle
      hrr(:,:,a,b) = hrr(:,:,a,b) - reshape((/rrc(1,b,ic),rrc(2,b,ic),rrc(3,b,ic),rrc(2,b,ic),rrc(4,b,ic), &
                                             rrc(5,b,ic),rrc(3,b,ic),rrc(5,b,ic),rrc(6,b,ic)/),(/3,3/))
   enddo
enddo
endif
do a = 1,natoms
   do b = 1,natoms
      if (b .ne. a) hrr(:,:,a,a) = hrr(:,:,a,a) - hrr(:,:,a,b)
   enddo
enddo
deallocate(rrc, xj)
!$omp parallel do schedule(static) private(i)
do i = 1,ng
   fr(i) = beta + A0_(i) + rho(i)*(kr(i)*U0(i) + wr_(i)*W0_(i))
   fs(i) = rho(i)*ws_(i)*W0_(i)
   frr(i) = 2.0d0*(kr(i)*U0(i) + wr_(i)*W0_(i)) + rho(i)*(krr(i)*U0(i) + wrr(i)*W0_(i)) &
            + rho(i)*(kr(i)**2*UU(i) + 2.0d0*kr(i)*wr_(i)*UW(i) + wr_(i)**2*WW(i))
   frs(i) = ws_(i)*W0_(i) + rho(i)*(wrs(i)*W0_(i) + kr(i)*ws_(i)*UW(i) + wr_(i)*ws_(i)*WW(i))
   fss(i) = rho(i)*(wss(i)*W0_(i) + ws_(i)**2*WW(i))
enddo
!$omp end parallel do
end subroutine pair_sums

subroutine sums_blk(ni, i0, nj, j0, xj, ac, ge, rr)
integer,intent(in) :: ni, i0, nj, j0
real(8),intent(in) :: xj(ng,3)
real(8),intent(inout) :: ac(NB,6), ge(NB,3,3), rr(6)
real(8) :: a2(ni,6), g2(ni,3,3), xb(nj,3)
real(4) :: xi4(ni,3), xb4(nj,3), q4(nj)
a2 = 0.0d0 ; g2 = 0.0d0
if (qrel .gt. 0.0d0) then
   xi4 = xs(i0+1:i0+ni,:) ; xb4 = xs(j0+1:j0+nj,:) ; q4 = real(q(j0+1:j0+nj),4)
   call v10_block_sums4(ni, xi4, os(i0+1), ks(i0+1), q(i0+1), nj, xb4, os(j0+1), ks(j0+1), q4, a2, g2, rr)
   ac(1:ni,:) = ac(1:ni,:) + a2
   ge(1:ni,:,:) = ge(1:ni,:,:) + g2
   return
endif
xb = xj(j0+1:j0+nj,:)
call v10_block_sums(ni, cx(1,i0+1), om(i0+1), ka(i0+1), q(i0+1), nj, xb, om(j0+1), ka(j0+1), q(j0+1), a2, g2, rr)
ac(1:ni,:) = ac(1:ni,:) + a2
ge(1:ni,:,:) = ge(1:ni,:,:) + g2
end subroutine sums_blk

subroutine vv10h_energy_gradient(nC, P, E, g, nocc, Co, FC)
integer,intent(in) :: nC, nocc
real(8),intent(in) :: P(nC,nC), Co(nC,nocc)
real(8),intent(out) :: E, g(3*natoms), FC(nC,nocc)
real(rk),allocatable :: ry(:,:), sy(:,:), wy(:,:)
real(8) :: hd(3*natoms,3*natoms)
integer :: i, y
E = beta*sum(q) + 0.5d0*dot_product(q, A0_)
allocate(ry(ng,3*natoms), sy(ng,3*natoms), wy(ng,3*natoms))
call local_derivs(nC, P, ry, sy, wy, hd, .false.)
do y = 1,3*natoms
   g(y) = 0.0d0
   do i = 1,ng
      g(y) = g(y) + rho(i)*(beta+A0_(i))*wy(i,y) + cw(i)*fr(i)*ry(i,y) + cw(i)*fs(i)*sy(i,y)
   enddo
enddo
do i = 1,ng
   g(3*own(i)-2:3*own(i)) = g(3*own(i)-2:3*own(i)) + q(i)*V0(:,i)
enddo
deallocate(ry, sy, wy)
call fock_c(nC, nocc, Co, FC)
end subroutine vv10h_energy_gradient

subroutine fock_c(nC, nocc, Co, FC)
integer,intent(in) :: nC, nocc
real(8),intent(in) :: Co(nC,nocc)
real(8),intent(out) :: FC(nC,nocc)
real(8),allocatable :: X0(:,:), X1(:,:,:), Cl(:,:), H(:,:), W(:,:), T(:,:)
integer :: gidx(nbf), sl(nsh), ic, n, i0, ns, nsl, k, m
FC = 0.0d0
do ic = 1,nch
   n = cn(ic) ; i0 = c0(ic)
   call xc_blk_shells(n, cx(1,i0+1), ns, gidx, nsl, sl)
   if (ns .eq. 0) cycle
   allocate(X0(ns,n), X1(ns,3,n), Cl(ns,nocc), H(ns,n), W(n,nocc), T(ns,nocc))
   call xc_blk_ao(n, cx(1,i0+1), ns, nsl, sl, X0, X1)
   Cl = Co(gidx(1:ns),:)
   do k = 1,n
      H(:,k) = cw(i0+k)*(0.5d0*fr(i0+k)*X0(:,k) + 2.0d0*fs(i0+k)*matmul(X1(:,:,k), gam(:,i0+k)))
   enddo
   W = matmul(transpose(H), Cl)
   T = matmul(X0, W)
   W = matmul(transpose(X0), Cl)
   T = T + matmul(H, W)
   do m = 1,ns
      FC(gidx(m),:) = FC(gidx(m),:) + T(m,:)
   enddo
   deallocate(X0, X1, Cl, H, W, T)
enddo
end subroutine fock_c

subroutine chunk_atoms(ns, gidx, o, nl, latom, ar0, ar1)
integer,intent(in) :: ns, gidx(ns), o
integer,intent(out) :: nl, latom(natoms+1), ar0(natoms+1), ar1(natoms+1)
integer :: m, a, last, oa, ob
nl = 0 ; last = 0 ; oa = 1 ; ob = 0
do m = 1,ns
   a = bf_atom(gidx(m))
   if (a .eq. o) then
      if (ob .eq. 0) oa = m
      ob = m
      last = a
      cycle
   endif
   if (a .ne. last) then
      nl = nl + 1
      latom(nl) = a ; ar0(nl) = m
   endif
   ar1(nl) = m
   last = a
enddo
latom(nl+1) = o ; ar0(nl+1) = oa ; ar1(nl+1) = ob
end subroutine chunk_atoms

subroutine local_derivs(nC, P, ry, sy, wy, hd, want2)
integer,intent(in) :: nC
real(8),intent(in) :: P(nC,nC)
real(rk),intent(out) :: ry(ng,3*natoms), sy(ng,3*natoms), wy(ng,3*natoms)
real(8),intent(inout) :: hd(3*natoms,3*natoms)
logical,intent(in) :: want2
integer :: ic, a, b, t, i, i0, i1, k
real(8),allocatable :: gv(:,:), dw(:,:,:), zr(:), ez(:), hw(:,:,:,:)
integer,parameter :: NSL_ = 4096
real(8) :: tl0, tl1, tl2
tl0 = omp_get_wtime()
!$omp parallel do schedule(static) private(i)
do i = 1,3*natoms
   ry(:,i) = 0.0 ; sy(:,i) = 0.0
enddo
!$omp end parallel do
!$omp parallel default(shared) private(ic,t)
block
   real(8),allocatable :: X0(:,:), X1(:,:,:), X2(:,:,:,:), X3(:,:,:), Pl(:,:), D0(:,:), D1(:,:,:), hl(:,:)
   real(8),allocatable :: rd(:,:,:), gd(:,:,:,:), Lm(:,:,:), Rm(:,:,:), F(:,:), h2(:,:,:,:), tt(:,:,:), Tv(:,:)
   real(8),allocatable :: X0r(:,:), X1r(:,:,:), X2r(:,:,:,:), v0(:), v1(:), v2w(:), X3r(:,:,:)
   integer,allocatable :: gidx(:), gid0(:), sl(:), latom(:), ar0(:), ar1(:)
   integer :: n, j0, ns, nsr, nsl, nl, la, lb, c, d, e, kk, m, y, x, mm
   real(8) :: v, v2, pd(6), g3(3)
   allocate(gidx(nbf), gid0(nbf), sl(nsh), latom(natoms+1), ar0(natoms+1), ar1(natoms+1), hl(3*natoms,3*natoms))
   hl = 0.0d0
   !$omp do schedule(static,1)
   do ic = 1,nch
      n = cn(ic) ; j0 = c0(ic)
      call xc_blk_shells(n, cx(1,j0+1), nsr, gidx, nsl, sl)
      if (nsr .eq. 0) cycle
      gid0(1:nsr) = gidx(1:nsr)
      allocate(X0r(nsr,n), X1r(nsr,3,n), X2r(nsr,3,3,n), v0(nsr*n), v1(3*nsr*n), v2w(9*nsr*n))
      call xc_blk_ao(n, cx(1,j0+1), nsr, nsl, sl, X0r, X1r, X2r)
      call xc_blk_compress(n, nsr, X0r, X1r, X2r, .true., gidx, vthr2, ns, v0, v1, v2w)
      if (ns .eq. 0) then
         deallocate(X0r, X1r, X2r, v0, v1, v2w)
         cycle
      endif
      call chunk_atoms(ns, gidx, cown(ic), nl, latom, ar0, ar1)
      allocate(X0(ns,n), X1(ns,3,n), X2(ns,3,3,n), Pl(ns,ns), D0(ns,n), D1(ns,3,n))
      allocate(rd(n,3,nl+1), gd(n,3,3,nl+1))
      X0 = reshape(v0(1:ns*n), (/ns,n/)) ; X1 = reshape(v1(1:3*ns*n), (/ns,3,n/)) ; X2 = reshape(v2w(1:9*ns*n), (/ns,3,3,n/))
      deallocate(X0r, X1r, X2r, v0, v1, v2w)
      do m = 1,ns
         Pl(:,m) = P(gidx(1:ns),gidx(m))
      enddo
      call dgemm('N','N',ns,n,ns,1.0d0,Pl,ns,X0,ns,0.0d0,D0,ns)
      call dgemm('N','N',ns,3*n,ns,1.0d0,Pl,ns,X1,ns,0.0d0,D1,ns)
      rd(:,:,nl+1) = 0.0d0 ; gd(:,:,:,nl+1) = 0.0d0
      do la = 1,nl
         do c = 1,3
            do kk = 1,n
               v = 0.0d0 ; g3 = 0.0d0
               do m = ar0(la),ar1(la)
                  v = v - 2.0d0*X1(m,c,kk)*D0(m,kk)
                  do e = 1,3
                     g3(e) = g3(e) - 2.0d0*(X2(m,e,c,kk)*D0(m,kk) + X1(m,c,kk)*D1(m,e,kk))
                  enddo
               enddo
               rd(kk,c,la) = v ; gd(kk,:,c,la) = g3
            enddo
         enddo
         rd(:,:,nl+1) = rd(:,:,nl+1) - rd(:,:,la)
         gd(:,:,:,nl+1) = gd(:,:,:,nl+1) - gd(:,:,:,la)
      enddo
      do la = 1,nl+1
         do c = 1,3
            y = 3*(latom(la)-1) + c
            do kk = 1,n
               ry(j0+kk,y) = real(rd(kk,c,la),rk)
               sy(j0+kk,y) = real(2.0d0*dot_product(gam(:,j0+kk), gd(kk,:,c,la)),rk)
            enddo
         enddo
      enddo
      if (want2) then
         allocate(X3(ns,6,n), Tv(3,n), tt(ns,3,n), Lm(ns,3,n), Rm(ns,3,n), F(3*ns,3*ns), h2(3,nl+1,3,nl+1))
         h2 = 0.0d0
         do kk = 1,n
            Tv(:,kk) = 2.0d0*cw(j0+kk)*fs(j0+kk)*gam(:,j0+kk)
         enddo
         allocate(X3r(nsr,6,n))
         call xc_blk_ao3(n, cx(1,j0+1), nsr, nsl, sl, Tv, X3r)
         mm = 0
         do m = 1,nsr
            if (mm .ge. ns) exit
            if (gid0(m) .ne. gidx(mm+1)) cycle
            mm = mm + 1
            X3(mm,:,:) = X3r(m,:,:)
         enddo
         deallocate(X3r)
         do kk = 1,n
            do c = 1,3
               do m = 1,ns
                  tt(m,c,kk) = Tv(1,kk)*X2(m,1,c,kk) + Tv(2,kk)*X2(m,2,c,kk) + Tv(3,kk)*X2(m,3,c,kk)
               enddo
            enddo
            Lm(:,:,kk) = cw(j0+kk)*fr(j0+kk)*X1(:,:,kk) + tt(:,:,kk)
         enddo
         call dgemm('N','T',3*ns,3*ns,n,1.0d0,Lm,3*ns,X1,3*ns,0.0d0,F,3*ns)
         call dgemm('N','T',3*ns,3*ns,n,1.0d0,X1,3*ns,tt,3*ns,1.0d0,F,3*ns)
         do lb = 1,nl
            do e = 1,3
               do la = 1,nl
                  do c = 1,3
                     v = 0.0d0
                     do mm = ar0(lb),ar1(lb)
                        do m = ar0(la),ar1(la)
                           v = v + Pl(m,mm)*F(m+(c-1)*ns, mm+(e-1)*ns)
                        enddo
                     enddo
                     h2(c,la,e,lb) = h2(c,la,e,lb) + 2.0d0*v
                  enddo
               enddo
            enddo
         enddo
         do la = 1,nl
            pd = 0.0d0
            do kk = 1,n
               v2 = cw(j0+kk)*fr(j0+kk)
               do m = ar0(la),ar1(la)
                  v = v2*D0(m,kk) + Tv(1,kk)*D1(m,1,kk) + Tv(2,kk)*D1(m,2,kk) + Tv(3,kk)*D1(m,3,kk)
                  pd(1) = pd(1) + X2(m,1,1,kk)*v + X3(m,1,kk)*D0(m,kk)
                  pd(2) = pd(2) + X2(m,1,2,kk)*v + X3(m,2,kk)*D0(m,kk)
                  pd(3) = pd(3) + X2(m,1,3,kk)*v + X3(m,3,kk)*D0(m,kk)
                  pd(4) = pd(4) + X2(m,2,2,kk)*v + X3(m,4,kk)*D0(m,kk)
                  pd(5) = pd(5) + X2(m,2,3,kk)*v + X3(m,5,kk)*D0(m,kk)
                  pd(6) = pd(6) + X2(m,3,3,kk)*v + X3(m,6,kk)*D0(m,kk)
               enddo
            enddo
            h2(:,la,:,la) = h2(:,la,:,la) + 2.0d0*reshape((/pd(1),pd(2),pd(3),pd(2),pd(4),pd(5),pd(3),pd(5),pd(6)/),(/3,3/))
         enddo
         do lb = 1,nl
            do la = 1,nl
               h2(:,nl+1,:,lb) = h2(:,nl+1,:,lb) - h2(:,la,:,lb)
            enddo
         enddo
         do lb = 1,nl
            h2(:,lb,:,nl+1) = transpose(h2(:,nl+1,:,lb))
            h2(:,nl+1,:,nl+1) = h2(:,nl+1,:,nl+1) - h2(:,nl+1,:,lb)
         enddo
         do lb = 1,nl+1
            do e = 1,3
               do la = 1,nl+1
                  do c = 1,3
                     v = 0.0d0
                     do d = 1,3
                        do kk = 1,n
                           v = v + cw(j0+kk)*fs(j0+kk)*gd(kk,d,c,la)*gd(kk,d,e,lb)
                        enddo
                     enddo
                     h2(c,la,e,lb) = h2(c,la,e,lb) + 2.0d0*v
                  enddo
               enddo
            enddo
         enddo
         do lb = 1,nl+1
            do e = 1,3
               y = 3*(latom(lb)-1) + e
               do la = 1,nl+1
                  do c = 1,3
                     x = 3*(latom(la)-1) + c
                     hl(x,y) = hl(x,y) + h2(c,la,e,lb)
                  enddo
               enddo
            enddo
         enddo
         deallocate(X3, Tv, tt, Lm, Rm, F, h2)
      endif
      deallocate(X0, X1, X2, Pl, D0, D1, rd, gd)
   enddo
   !$omp end do
   if (want2) then
      do t = 0, omp_get_num_threads()-1
         !$omp barrier
         if (omp_get_thread_num() .eq. t) hd = hd + hl
      enddo
   endif
end block
!$omp end parallel
tl1 = omp_get_wtime()
allocate(gv(natoms,3), zr(NSL_), ez(NSL_))
zr = 0.0d0 ; ez = 0.0d0
do i0 = 1,ng,NSL_
   i1 = min(ng, i0+NSL_-1)
   allocate(dw(3,natoms,i1-i0+1))
   call vv10_nlc_weight_gradient(i1-i0+1, cx(1,i0), own(i0), 1, zr, ez, cw(i0), 0.0d0, gv, dw)
   do a = 1,natoms
      do b = 1,3
         do k = i0,i1
            wy(k,3*(a-1)+b) = real(dw(b,a,k-i0+1),rk)
         enddo
      enddo
   enddo
   deallocate(dw)
enddo
deallocate(gv, zr, ez)
tl2 = omp_get_wtime()
if (want2) then
   allocate(hw(natoms,3,natoms,3))
   call vv10_nlc_weight_hessian(ng, cx, own, cw, rho*(beta+A0_), hw)
   do b = 1,natoms
      do k = 1,3
         do a = 1,natoms
            do i = 1,3
               hd(3*(a-1)+i,3*(b-1)+k) = hd(3*(a-1)+i,3*(b-1)+k) + hw(a,i,b,k)
            enddo
         enddo
      enddo
   enddo
   deallocate(hw)
   if (engine_verbose .ge. 2) print '(A,3F8.2)', ' VV10 Hessian local: s density / weights'' first / second derivatives ', &
      tl1-tl0, tl2-tl1, omp_get_wtime()-tl2
endif
end subroutine local_derivs

subroutine id_build(set, nc_, tol)
type(idset_t),intent(inout) :: set
integer,intent(in) :: nc_
real(8),intent(in) :: tol
integer :: ic, jc, b, m, nt
real(8) :: ref, t0
real(8),allocatable :: cm(:)
integer,allocatable :: st(:), en(:)
t0 = omp_get_wtime()
set%nch = nc_
allocate(st(nch), en(nch))
m = 0
ic = 1
do while (ic .le. nch)
   jc = ic
   do while (jc .lt. nch)
      if (cown(jc+1) .ne. cown(ic)) exit
      if (c0(jc+1) + cn(jc+1) - c0(ic) .gt. NBK) exit
      jc = jc + 1
   enddo
   m = m + 1
   st(m) = c0(ic) ; en(m) = c0(jc) + cn(jc)
   ic = jc + 1
enddo
set%nb = m
allocate(set%b(m), cm(m), set%cb(nch))
do b = 1,m
   do ic = 1,nch
      if (c0(ic) .ge. st(b) .and. c0(ic) .lt. en(b)) set%cb(ic) = b
   enddo
enddo
do b = 1,m
   set%b(b)%p0 = st(b) ; set%b(b)%np = en(b) - st(b)
enddo
!$omp parallel do schedule(dynamic) private(b)
do b = 1,m
   call id_colmax(set%b(b), nc_, cm(b))
enddo
!$omp end parallel do
ref = maxval(cm)
!$omp parallel do schedule(dynamic) private(b)
do b = 1,m
   call id_block(set%b(b), nc_, tol*ref)
enddo
!$omp end parallel do
nt = 0
do b = 1,m
   set%b(b)%s0 = nt
   nt = nt + set%b(b)%r
enddo
set%rtot = nt
if (engine_verbose .ge. 2) print '(A,I2,A,I0,A,I0,A,I0,A,F7.2)', ' VV10 low-rank kernel, channels ', nc_, ': blocks ', m, &
   '  selected ', nt, ' of ', nc_*ng, '  s', omp_get_wtime()-t0
deallocate(st, en, cm)
end subroutine id_build

subroutine id_sample(p0, np, rows)
integer,intent(in) :: p0, np
integer,intent(out) :: rows(NROW)
real(8),allocatable :: cum(:)
real(8) :: cen(3), d, u, tot
integer :: i, lo, hi, mid, k
allocate(cum(ng))
cen = sum(cx(:,p0+1:p0+np),2)/dble(np)
tot = 0.0d0
do i = 1,ng
   d = sqrt(sum((cx(:,i)-cen)**2))
   tot = tot + abs(q(i))/(1.0d0 + (d/4.0d0)**4)
   cum(i) = tot
enddo
u = 0.5d0
do k = 1,NROW
   u = u + 0.6180339887498949d0
   u = u - aint(u)
   lo = 1 ; hi = ng
   do while (lo .lt. hi)
      mid = (lo+hi)/2
      if (cum(mid) .lt. u*tot) then
         lo = mid + 1
      else
         hi = mid
      endif
   enddo
   rows(k) = lo
enddo
deallocate(cum)
end subroutine id_sample

subroutine id_scaled(bk, nc_, B)
type(idblk_t),intent(in) :: bk
integer,intent(in) :: nc_
real(8),intent(out) :: B(nc_*NROW,nc_*bk%np)
real(4),allocatable :: K(:,:), xr(:,:), xc(:,:), orow(:), krow(:)
integer :: rows(NROW), i, j, n, c, ii
real(8) :: rs, d
n = bk%np
call id_sample(bk%p0, n, rows)
allocate(K(nc_*NROW,nc_*n), xr(NROW,3), xc(n,3), orow(NROW), krow(NROW))
do i = 1,NROW
   xr(i,:) = xs(rows(i),:) ; orow(i) = os(rows(i)) ; krow(i) = ks(rows(i))
enddo
xc = xs(bk%p0+1:bk%p0+n,:)
if (nc_ .eq. 2) then
   call v10_block_k2(NROW, xr(1,1), xr(1,2), xr(1,3), orow, krow, n, xc(1,1), xc(1,2), xc(1,3), &
                     os(bk%p0+1), ks(bk%p0+1), nc_*NROW, K)
else
   call v10_block_k3(NROW, xr(1,1), xr(1,2), xr(1,3), orow, krow, n, xc(1,1), xc(1,2), xc(1,3), &
                     os(bk%p0+1), ks(bk%p0+1), nc_*NROW, K)
endif
do j = 1,nc_*n
   d = id_scale(bk, nc_, j)
   do c = 1,nc_
      do i = 1,NROW
         ii = (c-1)*NROW + i
         if (c .eq. 1) then
            rs = 1.0d0
         else if (c .eq. nc_) then
            rs = om(rows(i))
         else
            rs = ka(rows(i))
         endif
         B(ii,j) = rs*dble(K(ii,j))*d
      enddo
   enddo
enddo
deallocate(K, xr, xc, orow, krow)
end subroutine id_scaled

real(8) function id_scale(bk, nc_, j)
type(idblk_t),intent(in) :: bk
integer,intent(in) :: nc_, j
integer :: c, p
real(8) :: qq
c = (j-1)/bk%np + 1
p = bk%p0 + j - (c-1)*bk%np
qq = max(abs(q(p)), 1.0d-10)
if (c .eq. 1) then
   id_scale = qq
else if (c .eq. nc_) then
   id_scale = qq*om(p)
else
   id_scale = qq*ka(p)
endif
end function id_scale

subroutine id_colmax(bk, nc_, cm)
type(idblk_t),intent(in) :: bk
integer,intent(in) :: nc_
real(8),intent(out) :: cm
real(8),allocatable :: B(:,:)
integer :: j
allocate(B(nc_*NROW,nc_*bk%np))
call id_scaled(bk, nc_, B)
cm = 0.0d0
do j = 1,nc_*bk%np
   cm = max(cm, sqrt(sum(B(:,j)**2)))
enddo
deallocate(B)
end subroutine id_colmax

subroutine id_block(bk, nc_, thr)
type(idblk_t),intent(inout) :: bk
integer,intent(in) :: nc_
real(8),intent(in) :: thr
real(8),allocatable :: B(:,:), G(:,:), L(:,:), dg(:), R11(:,:), W(:,:)
integer,allocatable :: piv(:), ord(:)
logical,allocatable :: used(:)
integer :: n, k, j, p, r, i, c, m, kmax
real(8) :: pv
n = nc_*bk%np
kmax = min(n, nc_*NROW)
allocate(B(nc_*NROW,n), G(n,n), L(n,kmax), dg(n), piv(kmax), used(n))
call id_scaled(bk, nc_, B)
call dsyrk('U','T',n,nc_*NROW,1.0d0,B,nc_*NROW,0.0d0,G,n)
deallocate(B)
do j = 1,n
   do i = j+1,n
      G(i,j) = G(j,i)
   enddo
   dg(j) = G(j,j)
enddo
used = .false.
r = 0
do k = 1,kmax
   p = maxloc(dg, 1, .not. used)
   if (k .gt. 1 .and. dg(p) .lt. thr*thr) exit
   r = k
   piv(k) = p ; used(p) = .true.
   pv = sqrt(dg(p))
   L(:,k) = G(:,p)
   if (k .gt. 1) call dgemv('N',n,k-1,-1.0d0,L,n,L(p,1),n,1.0d0,L(1,k),1)
   L(:,k) = L(:,k)/pv
   do j = 1,n
      if (used(j)) then
         if (j .ne. p) L(j,k) = 0.0d0
      else
         dg(j) = dg(j) - L(j,k)**2
      endif
   enddo
   L(p,k) = pv
enddo
allocate(ord(r), R11(r,r), W(r,n))
do k = 1,r
   ord(k) = piv(k)
   do j = 1,r
      R11(j,k) = merge(L(piv(k),j), 0.0d0, j .le. k)
   enddo
enddo
do j = 1,n
   W(:,j) = L(j,1:r)
enddo
call dtrsm('L','U','N','N',r,n,1.0d0,R11,r,W,r)
do k = 1,r
   W(:,piv(k)) = 0.0d0
   W(k,piv(k)) = 1.0d0
enddo
do i = 1,r-1
   do j = i+1,r
      if (ord(j) .lt. ord(i)) then
         p = ord(i) ; ord(i) = ord(j) ; ord(j) = p
      endif
   enddo
enddo
bk%r = r
allocate(bk%ip(r), bk%ich(r), bk%T(r,n), bk%x(r,3), bk%o(r), bk%k(r))
bk%sc = r
do i = 1,r
   c = (ord(i)-1)/bk%np + 1
   bk%ich(i) = c
   bk%ip(i) = bk%p0 + ord(i) - (c-1)*bk%np
   bk%x(i,:) = xs(bk%ip(i),:) ; bk%o(i) = os(bk%ip(i)) ; bk%k(i) = ks(bk%ip(i))
enddo
do c = 1,nc_
   bk%sc(c) = count(bk%ich .lt. c)
enddo
bk%sc(nc_+1) = r
do i = 1,r
   do k = 1,r
      if (piv(k) .eq. ord(i)) m = k
   enddo
   do j = 1,n
      bk%T(i,j) = real(W(m,j)*id_scale(bk,nc_,ord(i))/id_scale(bk,nc_,j),4)
   enddo
enddo
bk%cen = sum(cx(:,bk%p0+1:bk%p0+bk%np),2)/dble(bk%np)
bk%rad = 0.0d0
do i = bk%p0+1, bk%p0+bk%np
   bk%rad = max(bk%rad, sqrt(sum((cx(:,i)-bk%cen)**2)))
enddo
deallocate(G, L, dg, piv, used, ord, R11, W)
end subroutine id_block

subroutine id_layout(use_id, set, nc_, ic, p0, np, off)
logical,intent(in) :: use_id
type(idset_t),intent(in) :: set
integer,intent(in) :: nc_, ic
integer,intent(out) :: p0, np, off
integer :: b
if (use_id) then
   b = set%cb(ic)
   p0 = nc_*set%b(b)%p0 ; np = set%b(b)%np ; off = c0(ic) - set%b(b)%p0
else
   p0 = nc_*c0(ic) ; np = cn(ic) ; off = 0
endif
end subroutine id_layout

subroutine id_apply(set, nt, Zin, Zout)
type(idset_t),intent(in) :: set
integer,intent(in) :: nt
real(4),intent(in) :: Zin(set%nch*ng,nt)
real(4),intent(out) :: Zout(set%nch*ng,nt)
real(4),allocatable :: Zs(:,:), Zo(:,:)
integer :: b, nc_
nc_ = set%nch
allocate(Zs(set%rtot,nt), Zo(set%rtot,nt))
call openblas_set_num_threads(1)
!$omp parallel do schedule(dynamic) private(b)
do b = 1,set%nb
   call sgemm('N','N',set%b(b)%r,nt,nc_*set%b(b)%np,1.0,set%b(b)%T,set%b(b)%r, &
              Zin(nc_*set%b(b)%p0+1,1),nc_*ng,0.0,Zs(set%b(b)%s0+1,1),set%rtot)
enddo
!$omp end parallel do
!$omp parallel default(shared) private(b)
block
   real(4),allocatable :: K(:,:), O1(:,:)
   real(8),allocatable :: Od(:,:)
   integer :: jb, ri, rj, rm
   rm = maxval(set%b(:)%r)
   allocate(K(rm,rm), O1(rm,nt), Od(rm,nt))
   !$omp do schedule(dynamic)
   do b = 1,set%nb
      ri = set%b(b)%r
      Od(1:ri,:) = 0.0d0
      do jb = 1,set%nb
         if (sqrt(sum((set%b(b)%cen-set%b(jb)%cen)**2)) - set%b(b)%rad - set%b(jb)%rad .gt. vv10_rcut_val()) cycle
         rj = set%b(jb)%r
         call v10_sel(nc_, ri, set%b(b)%sc, set%b(b)%x, set%b(b)%o, set%b(b)%k, &
                      rj, set%b(jb)%sc, set%b(jb)%x, set%b(jb)%o, set%b(jb)%k, K, rm)
         call sgemm('N','N',ri,nt,rj,1.0,K,rm,Zs(set%b(jb)%s0+1,1),set%rtot,0.0,O1,rm)
         Od(1:ri,:) = Od(1:ri,:) + O1(1:ri,:)
      enddo
      Zo(set%b(b)%s0+1:set%b(b)%s0+ri,:) = real(Od(1:ri,:),4)
   enddo
   !$omp end do
end block
!$omp end parallel
!$omp parallel do schedule(dynamic) private(b)
do b = 1,set%nb
   call sgemm('T','N',nc_*set%b(b)%np,nt,set%b(b)%r,1.0,set%b(b)%T,set%b(b)%r, &
              Zo(set%b(b)%s0+1,1),set%rtot,0.0,Zout(nc_*set%b(b)%p0+1,1),nc_*ng)
enddo
!$omp end parallel do
deallocate(Zs, Zo)
end subroutine id_apply

subroutine vv10h_direct(nC, P, nocc, Co, d2E, FCy, nocb, Cb, FCb)
integer,intent(in) :: nC, nocc
real(8),intent(in) :: P(nC,nC), Co(nC,nocc)
real(8),intent(out) :: d2E(3,natoms,3,natoms)
real(8),intent(inout) :: FCy(nC,nocc,3,natoms)
integer,intent(in),optional :: nocb
real(8),intent(in),optional :: Cb(nC,*)
real(8),intent(inout),optional :: FCb(nC,*)
real(rk),allocatable :: ry(:,:), sy(:,:), wy(:,:)
real(8),allocatable :: hd(:,:), hz(:,:), hr(:,:), fa(:,:), f1(:,:), f2(:,:), ga(:,:), g1(:,:), g2(:,:)
integer :: n3, b0, b1, nby, y, a, b, nbat, ic
real(8) :: t0, t1, t2, t3, t4, t5, vz
type(idset_t) :: set3
logical :: use_id
n3 = 3*natoms
t0 = omp_get_wtime()
allocate(ry(ng,n3), sy(ng,n3), wy(ng,n3), hd(n3,n3), hz(n3,n3), hr(n3,n3))
hd = 0.0d0
call local_derivs(nC, P, ry, sy, wy, hd, .true.)
t1 = omp_get_wtime()
hz = 0.0d0 ; hr = 0.0d0
t2 = 0.0d0 ; t3 = 0.0d0 ; t5 = 0.0d0
use_id = vv10h_tol_rhs .gt. 0.0d0 .and. ng .ge. ID_MIN
if (use_id) call id_build(set3, 3, vv10h_tol_rhs)
nbat = max(1, min(natoms, int(1.0d9/(dble(ng)*8.0d0*18.0d0))))
do b0 = 1,natoms,nbat
   b1 = min(natoms, b0+nbat-1)
   nby = 3*(b1-b0+1)
   allocate(fa(ng,nby), f1(ng,nby), f2(ng,nby), ga(ng,nby), g1(ng,nby), g2(ng,nby))
   vz = omp_get_wtime()
   call nonlocal_first(use_id, set3, b0, b1, nby, ry(1,3*b0-2), sy(1,3*b0-2), wy(1,3*b0-2), fa, f1, f2, ga, g1, g2)
   t2 = t2 + (omp_get_wtime() - vz)
   t4 = omp_get_wtime()
   !$omp parallel default(shared) private(ic)
   block
      real(8),allocatable :: Wx(:,:), Rx(:,:), Sx(:,:), Y1(:,:), Y2(:,:), Y3(:,:), zl(:,:), rl(:,:)
      integer :: i0, ni, ii, xx, yy, tt_
      allocate(Wx(NB,n3), Rx(NB,n3), Sx(NB,n3), Y1(NB,nby), Y2(NB,nby), Y3(NB,nby), zl(n3,nby), rl(n3,nby))
      zl = 0.0d0 ; rl = 0.0d0
      !$omp do schedule(static,1)
      do ic = 1,nch
         i0 = c0(ic) ; ni = cn(ic)
         do xx = 1,n3
            do ii = 1,ni
               Wx(ii,xx) = dble(wy(i0+ii,xx)) ; Rx(ii,xx) = dble(ry(i0+ii,xx)) ; Sx(ii,xx) = dble(sy(i0+ii,xx))
            enddo
         enddo
         do yy = 1,nby
            do ii = 1,ni
               Y1(ii,yy) = dble(ry(i0+ii,3*(b0-1)+yy))*(beta+A0_(i0+ii)) + rho(i0+ii)*fa(i0+ii,yy)
               Y2(ii,yy) = dble(wy(i0+ii,3*(b0-1)+yy))*fr(i0+ii) + cw(i0+ii)*f1(i0+ii,yy)
               Y3(ii,yy) = dble(wy(i0+ii,3*(b0-1)+yy))*fs(i0+ii) + cw(i0+ii)*f2(i0+ii,yy)
            enddo
         enddo
         call dgemm('T','N',n3,nby,ni,1.0d0,Wx,NB,Y1,NB,1.0d0,zl,n3)
         call dgemm('T','N',n3,nby,ni,1.0d0,Rx,NB,Y2,NB,1.0d0,zl,n3)
         call dgemm('T','N',n3,nby,ni,1.0d0,Sx,NB,Y3,NB,1.0d0,zl,n3)
         do yy = 1,nby
            do ii = 1,ni
               Y1(ii,yy) = rho(i0+ii)*ga(i0+ii,yy)
               Y2(ii,yy) = cw(i0+ii)*g1(i0+ii,yy)
               Y3(ii,yy) = cw(i0+ii)*g2(i0+ii,yy)
            enddo
         enddo
         call dgemm('T','N',n3,nby,ni,1.0d0,Wx,NB,Y1,NB,1.0d0,rl,n3)
         call dgemm('T','N',n3,nby,ni,1.0d0,Rx,NB,Y2,NB,1.0d0,rl,n3)
         call dgemm('T','N',n3,nby,ni,1.0d0,Sx,NB,Y3,NB,1.0d0,rl,n3)
      enddo
      !$omp end do
      do tt_ = 0,omp_get_num_threads()-1
         !$omp barrier
         if (omp_get_thread_num() .eq. tt_) then
            hz(:,3*b0-2:3*b0-3+nby) = hz(:,3*b0-2:3*b0-3+nby) + zl
            hr(:,3*b0-2:3*b0-3+nby) = hr(:,3*b0-2:3*b0-3+nby) + rl
         endif
      enddo
   end block
   !$omp end parallel
   t5 = t5 + (omp_get_wtime() - t4)
   vz = omp_get_wtime()
   if (nocc .gt. 0) then
      !$omp parallel do schedule(static) private(y)
      do y = 1,nby
         f1(:,y) = f1(:,y) + g1(:,y)
         f2(:,y) = f2(:,y) + g2(:,y)
      enddo
      !$omp end parallel do
      call fock_deriv(nC, P, nocc, Co, b0, nby, wy(1,3*b0-2), f1, f2, FCy(1,1,1,b0))
      if (present(nocb)) then
         if (nocb .gt. 0) call fock_deriv(nC, P, nocb, Cb, b0, nby, wy(1,3*b0-2), f1, f2, FCb(1,1+3*(b0-1)*nocb))
      endif
   endif
   t3 = t3 + (omp_get_wtime() - vz)
   deallocate(fa, f1, f2, ga, g1, g2)
enddo
hd = hd + hz + hr + transpose(hr)
do b = 1,natoms
   do a = 1,natoms
      d2E(:,a,:,b) = hd(3*a-2:3*a,3*b-2:3*b) + hrr(:,:,a,b)
   enddo
enddo
if (engine_verbose .ge. 2) then
   print '(A,I0,A,I0,A,5F9.2)', ' VV10 Hessian: active points ', ng, ' chunks ', nch, &
      '  s local/pair/contract/dF/total:', t1-t0, t2, t5, t3, omp_get_wtime()-t0
   print '(A,ES10.2)', ' VV10 Hessian: asymmetry of the fixed-density part ', maxval(abs(hd - transpose(hd)))
endif
deallocate(ry, sy, wy, hd, hz, hr)
end subroutine vv10h_direct

subroutine nonlocal_first(use_id, set, b0, b1, ny, ry, sy, wy, fa, f1, f2, ga, g1, g2)
logical,intent(in) :: use_id
type(idset_t),intent(in) :: set
integer,intent(in) :: b0, b1, ny
real(rk),intent(in) :: ry(ng,ny), sy(ng,ny), wy(ng,ny)
real(8),intent(out) :: fa(ng,ny), f1(ng,ny), f2(ng,ny), ga(ng,ny), g1(ng,ny), g2(ng,ny)
real(4),allocatable :: Zin(:,:), Zq(:,:)
real(8),allocatable :: xj(:,:)
integer,allocatable :: ncol(:), lcol(:,:)
real(4),allocatable :: gsb(:,:,:,:)
real(4),parameter :: ZTHR = 1.0e-10
integer :: ic, jc, y
allocate(Zin(3*ng,ny), xj(ng,3), ncol(nch), lcol(ny,nch))
!$omp parallel do schedule(static) private(y,jc)
do y = 1,ny
   do jc = 1,nch
      block
         integer :: j, jj, p0, nj, off
         real(8) :: oy
         call id_layout(use_id, set, 3, jc, p0, nj, off)
         do j = 1,cn(jc)
            jj = c0(jc) + j
            oy = wr_(jj)*dble(ry(jj,y)) + ws_(jj)*dble(sy(jj,y))
            Zin(p0+off+j,y) = real(dble(wy(jj,y))*rho(jj) + cw(jj)*dble(ry(jj,y)),4)
            Zin(p0+nj+off+j,y) = real(q(jj)*kr(jj)*dble(ry(jj,y)),4)
            Zin(p0+2*nj+off+j,y) = real(q(jj)*oy,4)
         enddo
      end block
   enddo
enddo
!$omp end parallel do
do y = 1,ng
   xj(y,:) = cx(:,y)
enddo
if (use_id) then
   allocate(Zq(3*ng,ny))
   call id_apply(set, ny, Zin, Zq)
endif
!$omp parallel do schedule(static) private(jc,y)
do jc = 1,nch
   ncol(jc) = 0
   if (use_id) cycle
   do y = 1,ny
      if (maxval(abs(Zin(3*c0(jc)+1:3*(c0(jc)+cn(jc)),y))) .lt. ZTHR) cycle
      ncol(jc) = ncol(jc) + 1
      lcol(ncol(jc),jc) = y
   enddo
enddo
!$omp end parallel do
call openblas_set_num_threads(1)
!$omp parallel default(shared) private(ic,jc)
block
   real(4),allocatable :: K(:,:), Zo(:,:), Zc(:,:)
   real(8),allocatable :: Zd(:,:), ac(:,:), ge(:,:,:), gb(:,:,:,:)
   real(8) :: rr(6), a_, u_, w_, cr, cs
   integer :: ni, nj, i0, j0, i, ii, yy, b, d, m, nc, p0, off
   allocate(K(3*NB,3*NB), Zo(3*NB,ny), Zc(3*NB,ny), Zd(3*NB,ny), ac(NB,6), ge(NB,3,3), gb(NB,3,3,b0:b1))
   !$omp do schedule(dynamic)
   do ic = 1,nch
      i0 = c0(ic) ; ni = cn(ic)
      Zd = 0.0d0 ; gb = 0.0d0
      if (use_id) then
         call id_layout(use_id, set, 3, ic, p0, nj, off)
         do yy = 1,ny
            do i = 1,ni
               Zd(i,yy) = dble(Zq(p0+off+i,yy))
               Zd(ni+i,yy) = dble(Zq(p0+nj+off+i,yy))
               Zd(2*ni+i,yy) = dble(Zq(p0+2*nj+off+i,yy))
            enddo
         enddo
      endif
      do jc = 1,nch
         if (use_id .and. (allocated(gsav) .or. allocated(gsb))) exit
         if (far(ic,jc)) cycle
         j0 = c0(jc) ; nj = cn(jc)
         nc = ncol(jc)
         if (nc .gt. 0) then
            call v10_block_k3(ni, xs(i0+1,1), xs(i0+1,2), xs(i0+1,3), os(i0+1), ks(i0+1), &
                              nj, xs(j0+1,1), xs(j0+1,2), xs(j0+1,3), os(j0+1), ks(j0+1), 3*NB, K)
            do m = 1,nc
               Zc(1:3*nj,m) = Zin(3*j0+1:3*(j0+nj),lcol(m,jc))
            enddo
            call sgemm('N','N',3*ni,nc,3*nj,1.0,K,3*NB,Zc,3*NB,0.0,Zo,3*NB)
            do m = 1,nc
               Zd(1:3*ni,lcol(m,jc)) = Zd(1:3*ni,lcol(m,jc)) + Zo(1:3*ni,m)
            enddo
         endif
         if (.not. allocated(gsav) .and. .not. allocated(gsb)) then
            if (cown(jc) .ge. b0 .and. cown(jc) .le. b1) then
               ge(1:ni,:,:) = 0.0d0
               call sums_blk(ni, i0, nj, j0, xj, ac, ge, rr)
               gb(1:ni,:,:,cown(jc)) = gb(1:ni,:,:,cown(jc)) + ge(1:ni,:,:)
            endif
         endif
      enddo
      if (allocated(gsav)) gb(1:ni,:,:,b0:b1) = gsav(i0+1:i0+ni,:,:,b0:b1)
      if (allocated(gsb)) gb(1:ni,:,:,b0:b1) = gsb(i0+1:i0+ni,:,:,b0:b1)
      do b = b0,b1
         do d = 1,3
            yy = 3*(b-b0) + d
            do i = 1,ni
               ii = i0 + i
               cr = dble(ry(ii,yy)) ; cs = dble(sy(ii,yy))
               a_ = Zd(i,yy) ; u_ = Zd(ni+i,yy) ; w_ = Zd(2*ni+i,yy)
               fa(ii,yy) = a_ + (U0(ii)*kr(ii) + W0_(ii)*wr_(ii))*cr + W0_(ii)*ws_(ii)*cs
               f1(ii,yy) = a_ + rho(ii)*(kr(ii)*u_ + wr_(ii)*w_) + frr(ii)*cr + frs(ii)*cs
               f2(ii,yy) = rho(ii)*ws_(ii)*w_ + frs(ii)*cr + fss(ii)*cs
               a_ = -gb(i,d,1,b) ; u_ = -gb(i,d,2,b) ; w_ = -gb(i,d,3,b)
               if (cown(ic) .eq. b) then
                  a_ = a_ + gtot(ii,d,1) ; u_ = u_ + gtot(ii,d,2) ; w_ = w_ + gtot(ii,d,3)
               endif
               ga(ii,yy) = a_
               g1(ii,yy) = a_ + rho(ii)*(kr(ii)*u_ + wr_(ii)*w_)
               g2(ii,yy) = rho(ii)*ws_(ii)*w_
            enddo
         enddo
      enddo
   enddo
   !$omp end do
end block
!$omp end parallel
if (engine_verbose .ge. 2 .and. .not. use_id) print '(A,F6.3)', &
   ' VV10 first derivatives: filled fraction of the columns ', dble(sum(ncol))/(dble(nch)*ny)
deallocate(Zin, xj, ncol, lcol)
if (allocated(gsb)) deallocate(gsb)
end subroutine nonlocal_first

subroutine fock_deriv(nC, P, nocc, Co, b0, ny, wy, f1y, f2y, FC)
integer,intent(in) :: nC, nocc, b0, ny
real(8),intent(in) :: P(nC,nC), Co(nC,nocc), f1y(ng,ny), f2y(ng,ny)
real(rk),intent(in) :: wy(ng,ny)
real(8),intent(inout) :: FC(nC,nocc,ny)
type(chunk_t),allocatable :: ch(:)
integer :: g0, ngr, ic, y
logical :: dev
real(4),allocatable :: gy(:,:,:), p1y(:,:), p2y(:,:)
dev = vh_dev
if (dev) then
   allocate(gy(ng,3,ny), p1y(ng,ny), p2y(ng,ny))
   !$omp parallel do schedule(static) private(y)
   do y = 1,ny
      gy(:,:,y) = 0.0
      p1y(:,y) = real(dble(wy(:,y))*fr + cw*f1y(:,y),4)
      p2y(:,y) = real(2.0d0*(dble(wy(:,y))*fs + cw*f2y(:,y)),4)
   enddo
   !$omp end parallel do
endif
ngr = max(8, 4*omp_get_max_threads())
allocate(ch(ngr))
call openblas_set_num_threads(1)
do g0 = 1,nch,ngr
   !$omp parallel do schedule(dynamic) private(ic)
   do ic = g0, min(nch, g0+ngr-1)
      call chunk_prep(nC, P, nocc, Co, ic, ch(ic-g0+1))
      if (dev .and. ch(ic-g0+1)%ns .gt. 0) call chunk_gy(ch(ic-g0+1), b0, ny, gy)
   enddo
   !$omp end parallel do
   !$omp parallel do schedule(dynamic) private(ic,y)
   do y = 1,ny
      do ic = g0, min(nch, g0+ngr-1)
         if (ch(ic-g0+1)%ns .gt. 0) call chunk_fc(nC, nocc, ch(ic-g0+1), b0, y, wy(1,y), f1y(1,y), f2y(1,y), &
            dev, FC(1,1,y))
      enddo
   enddo
   !$omp end parallel do
   do ic = g0, min(nch, g0+ngr-1)
      if (ch(ic-g0+1)%ns .gt. 0) deallocate(ch(ic-g0+1)%gidx, ch(ic-g0+1)%ar0, ch(ic-g0+1)%ar1, ch(ic-g0+1)%latom, &
         ch(ic-g0+1)%L2, ch(ic-g0+1)%X1, ch(ic-g0+1)%G2, ch(ic-g0+1)%BX, ch(ic-g0+1)%Col, ch(ic-g0+1)%psi, &
         ch(ic-g0+1)%dpsi, ch(ic-g0+1)%phi, ch(ic-g0+1)%QC, ch(ic-g0+1)%gd)
   enddo
enddo
deallocate(ch)
if (dev) deallocate(gy, p1y, p2y)
end subroutine fock_deriv

subroutine chunk_gy(c, b0, ny, gy)
type(chunk_t),intent(in) :: c
integer,intent(in) :: b0, ny
real(4),intent(inout) :: gy(ng,3,ny)
integer :: la, e, y, k
do la = 1,c%nl+1
   do e = 1,3
      y = 3*(c%latom(la)-b0) + e
      if (y .lt. 1 .or. y .gt. ny) cycle
      do k = 1,c%ng
         gy(c%i0+k,:,y) = real(c%gd(k,:,e,la),4)
      enddo
   enddo
enddo
end subroutine chunk_gy

subroutine chunk_prep(nC, P, nocc, Co, ic, c)
integer,intent(in) :: nC, nocc, ic
real(8),intent(in) :: P(nC,nC), Co(nC,nocc)
type(chunk_t),intent(inout) :: c
real(8),allocatable :: X0(:,:), X1(:,:,:), X2(:,:,:,:), Pl(:,:), D0(:,:), D1(:,:,:), T(:,:)
real(4),allocatable :: FC1(:,:)
real(8),allocatable :: X0r(:,:), X1r(:,:,:), X2r(:,:,:,:), v0(:), v1(:), v2w(:)
integer :: gidx(nbf), sl(nsh), lat(natoms+1), a0(natoms+1), a1(natoms+1)
integer :: n, ns, nsr, nsl, nl, i0, k, m, e, d, la, j, i
real(8) :: bv(3), g3(3)
n = cn(ic) ; i0 = c0(ic)
c%ng = n ; c%i0 = i0 ; c%o = cown(ic)
call xc_blk_shells(n, cx(1,i0+1), nsr, gidx, nsl, sl)
c%ns = 0
if (nsr .eq. 0) return
allocate(X0r(nsr,n), X1r(nsr,3,n), X2r(nsr,3,3,n), v0(nsr*n), v1(3*nsr*n), v2w(9*nsr*n))
call xc_blk_ao(n, cx(1,i0+1), nsr, nsl, sl, X0r, X1r, X2r)
call xc_blk_compress(n, nsr, X0r, X1r, X2r, .true., gidx, vthr2, ns, v0, v1, v2w)
c%ns = ns
if (ns .eq. 0) return
call chunk_atoms(ns, gidx, c%o, nl, lat, a0, a1)
c%nl = nl
allocate(X0(ns,n), X1(ns,3,n), X2(ns,3,3,n), Pl(ns,ns), D0(ns,n), D1(ns,3,n), T(ns,n), FC1(n,nocc))
X0 = reshape(v0(1:ns*n), (/ns,n/)) ; X1 = reshape(v1(1:3*ns*n), (/ns,3,n/)) ; X2 = reshape(v2w(1:9*ns*n), (/ns,3,3,n/))
deallocate(X0r, X1r, X2r, v0, v1, v2w)
allocate(c%gidx(ns), c%latom(nl+1), c%ar0(nl+1), c%ar1(nl+1))
allocate(c%L2(ns,2*n), c%X1(ns,n,3), c%G2(ns,n,3), c%BX(ns,n), c%Col(ns,nocc), c%psi(n,nocc), c%dpsi(n,nocc,3), &
         c%phi(n,nocc), c%QC(ns,nocc,3), c%gd(n,3,3,nl+1))
c%gidx = gidx(1:ns) ; c%latom = lat(1:nl+1) ; c%ar0 = a0(1:nl+1) ; c%ar1 = a1(1:nl+1)
do m = 1,ns
   Pl(:,m) = P(gidx(1:ns),gidx(m))
enddo
call dgemm('N','N',ns,n,ns,1.0d0,Pl,ns,X0,ns,0.0d0,D0,ns)
call dgemm('N','N',ns,3*n,ns,1.0d0,Pl,ns,X1,ns,0.0d0,D1,ns)
c%gd = 0.0d0
do la = 1,nl
   do e = 1,3
      do k = 1,n
         g3 = 0.0d0
         do m = a0(la),a1(la)
            do d = 1,3
               g3(d) = g3(d) - 2.0d0*(X2(m,d,e,k)*D0(m,k) + X1(m,e,k)*D1(m,d,k))
            enddo
         enddo
         c%gd(k,:,e,la) = g3
      enddo
   enddo
   c%gd(:,:,:,nl+1) = c%gd(:,:,:,nl+1) - c%gd(:,:,:,la)
enddo
do e = 1,3
   c%X1(:,:,e) = real(X1(:,e,:),4)
enddo
do i = 1,nocc
   c%Col(:,i) = real(Co(gidx(1:ns),i),4)
enddo
do k = 1,n
   j = i0 + k
   bv = 2.0d0*cw(j)*fs(j)*gam(:,j)
   do m = 1,ns
      c%L2(m,k) = real(X0(m,k),4)
      c%L2(m,n+k) = real(gam(1,j)*X1(m,1,k) + gam(2,j)*X1(m,2,k) + gam(3,j)*X1(m,3,k),4)
      c%BX(m,k) = real(bv(1)*X1(m,1,k) + bv(2)*X1(m,2,k) + bv(3)*X1(m,3,k),4)
   enddo
   do e = 1,3
      do m = 1,ns
         c%G2(m,k,e) = real(bv(1)*X2(m,1,e,k) + bv(2)*X2(m,2,e,k) + bv(3)*X2(m,3,e,k),4)
      enddo
   enddo
   T(:,k) = cw(j)*fr(j)*X0(:,k) + dble(c%BX(:,k))
enddo
call sgemm('T','N',n,nocc,ns,1.0,c%L2,ns,c%Col,ns,0.0,c%psi,n)
call sgemm('T','N',n,nocc,ns,1.0,c%L2(1,n+1),ns,c%Col,ns,0.0,c%phi,n)
do e = 1,3
   call sgemm('T','N',n,nocc,ns,1.0,c%X1(1,1,e),ns,c%Col,ns,0.0,c%dpsi(1,1,e),n)
enddo
FC1 = matmul(transpose(real(T,4)), c%Col)
do e = 1,3
   call sgemm('N','N',ns,nocc,n,1.0,c%X1(1,1,e),ns,FC1,n,0.0,c%QC(1,1,e),ns)
   call sgemm('N','N',ns,nocc,n,1.0,c%G2(1,1,e),ns,c%psi,n,1.0,c%QC(1,1,e),ns)
enddo
deallocate(X0, X1, X2, Pl, D0, D1, T, FC1)
end subroutine chunk_prep

subroutine chunk_fc(nC, nocc, c, b0, y, wy, f1y, f2y, dev, FC)
integer,intent(in) :: nC, nocc, b0, y
logical,intent(in) :: dev
type(chunk_t),intent(in) :: c
real(rk),intent(in) :: wy(ng)
real(8),intent(in) :: f1y(ng), f2y(ng)
real(8),intent(inout) :: FC(nC,nocc)
real(4) :: R(2*c%ng,nocc), OL(c%ns,nocc), f1(c%ng), c2(c%ng), bl(c%ng,3)
real(4),allocatable :: T1(:,:), T2(:,:), H2(:,:), S2(:,:)
integer :: b, e, la, m, k, i, r0, r1, j, n
real(4) :: sgn, w0
n = c%ng
b = b0 + (y-1)/3 ; e = y - 3*(b-b0)
la = 0
do m = 1,c%nl+1
   if (c%latom(m) .eq. b) la = m
enddo
if (dev .and. la .eq. 0) return
do k = 1,n
   j = c%i0 + k
   f1(k) = real(dble(wy(j))*fr(j) + cw(j)*f1y(j),4)
   c2(k) = real(2.0d0*(dble(wy(j))*fs(j) + cw(j)*f2y(j)),4)
enddo
if (dev) then
   f1 = 0.0 ; c2 = 0.0
endif
do i = 1,nocc
   do k = 1,n
      R(k,i) = f1(k)*c%psi(k,i) + c2(k)*c%phi(k,i)
      R(n+k,i) = c2(k)*c%psi(k,i)
   enddo
enddo
if (la .gt. 0) then
   allocate(T1(n,nocc), T2(n,nocc), H2(c%ns,2*n), S2(2*n,nocc))
   do k = 1,n
      j = c%i0 + k
      bl(k,:) = real(2.0d0*cw(j)*fs(j)*c%gd(k,:,e,la),4)
      if (dev) bl(k,:) = 0.0
      do m = 1,c%ns
         H2(m,k) = bl(k,1)*c%X1(m,k,1) + bl(k,2)*c%X1(m,k,2) + bl(k,3)*c%X1(m,k,3)
      enddo
   enddo
   H2(:,n+1:2*n) = c%BX
   T1 = 0.0 ; T2 = 0.0 ; OL = 0.0
   if (la .le. c%nl) then
      sgn = -1.0
      call addrows(c, nocc, e, c%ar0(la), c%ar1(la), sgn, T1, T2, OL)
   else
      sgn = 1.0
      r0 = c%ar0(la) ; r1 = c%ar1(la)
      call addrows(c, nocc, e, 1, r0-1, sgn, T1, T2, OL)
      call addrows(c, nocc, e, r1+1, c%ns, sgn, T1, T2, OL)
   endif
   do i = 1,nocc
      do k = 1,n
         w0 = real(cw(c%i0+k)*fr(c%i0+k),4)
         R(k,i) = R(k,i) + bl(k,1)*c%dpsi(k,i,1) + bl(k,2)*c%dpsi(k,i,2) + bl(k,3)*c%dpsi(k,i,3) &
                         + sgn*(w0*T1(k,i) + T2(k,i))
         S2(k,i) = c%psi(k,i) ; S2(n+k,i) = sgn*T1(k,i)
      enddo
   enddo
   call sgemm('N','N',c%ns,nocc,2*n,1.0,H2,c%ns,S2,2*n,1.0,OL,c%ns)
   call sgemm('N','N',c%ns,nocc,2*n,1.0,c%L2,c%ns,R,2*n,1.0,OL,c%ns)
   deallocate(T1, T2, H2, S2)
else
   call sgemm('N','N',c%ns,nocc,2*n,1.0,c%L2,c%ns,R,2*n,0.0,OL,c%ns)
endif
do i = 1,nocc
   do m = 1,c%ns
      FC(c%gidx(m),i) = FC(c%gidx(m),i) + dble(OL(m,i))
   enddo
enddo
end subroutine chunk_fc

subroutine addrows(c, nocc, e, r0, r1, sgn, T1, T2, OL)
type(chunk_t),intent(in) :: c
integer,intent(in) :: nocc, e, r0, r1
real(4),intent(in) :: sgn
real(4),intent(inout) :: T1(c%ng,nocc), T2(c%ng,nocc), OL(c%ns,nocc)
integer :: n
n = r1 - r0 + 1
if (n .le. 0) return
call sgemm('T','N',c%ng,nocc,n,1.0,c%X1(r0,1,e),c%ns,c%Col(r0,1),c%ns,1.0,T1,c%ng)
call sgemm('T','N',c%ng,nocc,n,1.0,c%G2(r0,1,e),c%ns,c%Col(r0,1),c%ns,1.0,T2,c%ng)
OL(r0:r1,:) = OL(r0:r1,:) + sgn*c%QC(r0:r1,:,e)
end subroutine addrows

subroutine vv10h_response(nC, nocc, Co, nt, L, Xt)
integer,intent(in) :: nC, nocc, nt
real(8),intent(in) :: Co(nC,nocc), L(nC,nocc,nt)
real(8),intent(inout) :: Xt(nC,nocc,nt)
integer :: t0, ntb, mt
mt = max(1, min(nt, int(1.0d9/(dble(ng)*4.0d0*8.0d0))))
do t0 = 1,nt,mt
   ntb = min(mt, nt-t0+1)
   call resp_batch(nC, nocc, Co, ntb, L(1,1,t0), Xt(1,1,t0))
enddo
end subroutine vv10h_response

subroutine resp_prep(nC, nocc, Co, ic, c)
integer,intent(in) :: nC, nocc, ic
real(8),intent(in) :: Co(nC,nocc)
type(rchunk_t),intent(inout) :: c
real(8),allocatable :: X0r(:,:), X1r(:,:,:), X0(:), X1(:)
real(4),allocatable :: Cl(:,:)
real(8) :: x2d(1)
integer :: gidx(nbf), sl(nsh), n, ns, nsl, ns2, i, k, m, e
n = cn(ic)
c%ng = n ; c%i0 = c0(ic) ; c%ns = 0
call xc_blk_shells(n, cx(1,c0(ic)+1), ns, gidx, nsl, sl)
if (ns .eq. 0) return
allocate(X0r(ns,n), X1r(ns,3,n), X0(ns*n), X1(3*ns*n))
call xc_blk_ao(n, cx(1,c0(ic)+1), ns, nsl, sl, X0r, X1r)
call xc_blk_compress(n, ns, X0r, X1r, x2d, .false., gidx, vthr, ns2, X0, X1, x2d)
c%ns = ns2
if (ns2 .eq. 0) return
allocate(c%gidx(ns2), c%X0(ns2,n), c%X1(ns2,n,3), c%Po(n,nocc), c%dPo(n,nocc,3), Cl(ns2,nocc))
c%gidx = gidx(1:ns2)
do k = 1,n
   do m = 1,ns2
      c%X0(m,k) = real(X0(m+(k-1)*ns2),4)
      do e = 1,3
         c%X1(m,k,e) = real(X1(m+(e-1)*ns2+(k-1)*3*ns2),4)
      enddo
   enddo
enddo
do i = 1,nocc
   Cl(:,i) = real(Co(gidx(1:ns2),i),4)
enddo
call sgemm('T','N',n,nocc,ns2,1.0,c%X0,ns2,Cl,ns2,0.0,c%Po,n)
do e = 1,3
   call sgemm('T','N',n,nocc,ns2,1.0,c%X1(1,1,e),ns2,Cl,ns2,0.0,c%dPo(1,1,e),n)
enddo
end subroutine resp_prep

subroutine resp_free(c)
type(rchunk_t),intent(inout) :: c
if (allocated(c%gidx)) deallocate(c%gidx, c%X0, c%X1, c%Po, c%dPo)
end subroutine resp_free

subroutine resp_batch(nC, nocc, Co, nt, L, Xt)
integer,intent(in) :: nC, nocc, nt
real(8),intent(in) :: Co(nC,nocc), L(nC,nocc,nt)
real(8),intent(inout) :: Xt(nC,nocc,nt)
real(4),allocatable :: rt(:,:), gt(:,:,:), Zin(:,:), Zq(:,:), p1(:,:), p2(:,:)
logical :: use_id
type(rchunk_t),allocatable :: ch(:)
integer :: ic, jc, t, g0, ngr
real(8) :: tt(4)
tt(1) = omp_get_wtime()
allocate(rt(ng,nt), gt(ng,3,nt), Zin(2*ng,nt), p1(ng,nt), p2(ng,nt))
call openblas_set_num_threads(1)
!$omp parallel do schedule(dynamic) private(ic) default(shared)
do ic = 1,nch
   block
      type(rchunk_t) :: c
      real(4),allocatable :: Lg(:,:), Z(:,:), Y(:,:)
      integer :: i, k, m, e, tt_, i0, n, ns
      real(4) :: s0, s1, s2, s3
      call resp_prep(nC, nocc, Co, ic, c)
      n = c%ng ; ns = c%ns ; i0 = c%i0
      if (ns .eq. 0) then
         rt(i0+1:i0+n,:) = 0.0 ; gt(i0+1:i0+n,:,:) = 0.0
      else
         allocate(Lg(ns,nocc), Z(n,nocc), Y(ns,n))
         do tt_ = 1,nt
            do i = 1,nocc
               do m = 1,ns
                  Lg(m,i) = real(L(c%gidx(m),i,tt_),4)
               enddo
            enddo
            call sgemm('T','N',n,nocc,ns,1.0,c%X0,ns,Lg,ns,0.0,Z,n)
            call sgemm('N','T',ns,n,nocc,1.0,Lg,ns,c%Po,n,0.0,Y,ns)
            do k = 1,n
               s0 = 0.0 ; s1 = 0.0 ; s2 = 0.0 ; s3 = 0.0
               !$omp simd reduction(+:s0,s1,s2,s3)
               do m = 1,ns
                  s0 = s0 + c%X0(m,k)*Y(m,k)
                  s1 = s1 + c%X1(m,k,1)*Y(m,k)
                  s2 = s2 + c%X1(m,k,2)*Y(m,k)
                  s3 = s3 + c%X1(m,k,3)*Y(m,k)
               enddo
               rt(i0+k,tt_) = 2.0*s0
               gt(i0+k,1,tt_) = 2.0*s1 ; gt(i0+k,2,tt_) = 2.0*s2 ; gt(i0+k,3,tt_) = 2.0*s3
            enddo
            do e = 1,3
               do i = 1,nocc
                  do k = 1,n
                     gt(i0+k,e,tt_) = gt(i0+k,e,tt_) + 2.0*c%dPo(k,i,e)*Z(k,i)
                  enddo
               enddo
            enddo
         enddo
         deallocate(Lg, Z, Y)
      endif
      call resp_free(c)
   end block
enddo
!$omp end parallel do
tt(2) = omp_get_wtime()
use_id = vv10h_tol_resp .gt. 0.0d0 .and. ng .ge. ID_MIN
if (use_id) then
   if (idr%nb .eq. 0) call id_build(idr, 2, vv10h_tol_resp)
   allocate(Zq(2*ng,nt))
endif
!$omp parallel do schedule(static) private(t,jc)
do t = 1,nt
   do jc = 1,nch
      block
         integer :: j, jj, p0, nj, off
         real(8) :: r_, s_
         call id_layout(use_id, idr, 2, jc, p0, nj, off)
         do j = 1,cn(jc)
            jj = c0(jc) + j
            r_ = dble(rt(jj,t))
            s_ = 2.0d0*(gam(1,jj)*dble(gt(jj,1,t)) + gam(2,jj)*dble(gt(jj,2,t)) + gam(3,jj)*dble(gt(jj,3,t)))
            Zin(p0+off+j,t) = real(cw(jj)*r_,4)
            Zin(p0+nj+off+j,t) = real(q(jj)*(wr_(jj)*r_ + ws_(jj)*s_),4)
         enddo
      end block
   enddo
enddo
!$omp end parallel do
if (use_id) call id_apply(idr, nt, Zin, Zq)
!$omp parallel default(shared) private(ic,jc)
block
   real(4),allocatable :: K(:,:), Zo(:,:)
   real(8),allocatable :: Zd(:,:)
   integer :: ni, nj, i0, j0, i, ii, yy, p0, off
   real(8) :: r_, s_, o1, o2
   allocate(K(2*NB,2*NB), Zo(2*NB,nt), Zd(2*NB,nt))
   !$omp do schedule(dynamic)
   do ic = 1,nch
      i0 = c0(ic) ; ni = cn(ic)
      if (use_id) then
         call id_layout(use_id, idr, 2, ic, p0, nj, off)
         do yy = 1,nt
            do i = 1,ni
               Zd(i,yy) = dble(Zq(p0+off+i,yy)) ; Zd(ni+i,yy) = dble(Zq(p0+nj+off+i,yy))
            enddo
         enddo
      else
         Zd = 0.0d0
         do jc = 1,nch
            if (far(ic,jc)) cycle
            j0 = c0(jc) ; nj = cn(jc)
            call v10_block_k2(ni, xs(i0+1,1), xs(i0+1,2), xs(i0+1,3), os(i0+1), ks(i0+1), &
                              nj, xs(j0+1,1), xs(j0+1,2), xs(j0+1,3), os(j0+1), ks(j0+1), 2*NB, K)
            call sgemm('N','N',2*ni,nt,2*nj,1.0,K,2*NB,Zin(2*j0+1,1),2*ng,0.0,Zo,2*NB)
            Zd(1:2*ni,:) = Zd(1:2*ni,:) + Zo(1:2*ni,:)
         enddo
      endif
      do yy = 1,nt
         do i = 1,ni
            ii = i0 + i
            r_ = dble(rt(ii,yy))
            s_ = 2.0d0*(gam(1,ii)*dble(gt(ii,1,yy)) + gam(2,ii)*dble(gt(ii,2,yy)) + gam(3,ii)*dble(gt(ii,3,yy)))
            o1 = Zd(i,yy) ; o2 = Zd(ni+i,yy)
            p1(ii,yy) = real(cw(ii)*(o1 + rho(ii)*wr_(ii)*o2 + frr(ii)*r_ + frs(ii)*s_),4)
            p2(ii,yy) = real(2.0d0*cw(ii)*(rho(ii)*ws_(ii)*o2 + frs(ii)*r_ + fss(ii)*s_),4)
         enddo
      enddo
   enddo
   !$omp end do
end block
!$omp end parallel
if (use_id) deallocate(Zq)
tt(3) = omp_get_wtime()
ngr = max(8, 4*omp_get_max_threads())
allocate(ch(ngr))
do g0 = 1,nch,ngr
   !$omp parallel do schedule(dynamic) private(ic)
   do ic = g0, min(nch, g0+ngr-1)
      call resp_prep(nC, nocc, Co, ic, ch(ic-g0+1))
   enddo
   !$omp end parallel do
   !$omp parallel do schedule(dynamic) private(ic,t)
   do t = 1,nt
      do ic = g0, min(nch, g0+ngr-1)
         if (ch(ic-g0+1)%ns .gt. 0) call resp_add(nC, nocc, ch(ic-g0+1), p1(1,t), p2(1,t), gt(1,1,t), Xt(1,1,t))
      enddo
   enddo
   !$omp end parallel do
   do ic = g0, min(nch, g0+ngr-1)
      call resp_free(ch(ic-g0+1))
   enddo
enddo
deallocate(ch, rt, gt, Zin, p1, p2)
tt(4) = omp_get_wtime()
if (engine_verbose .ge. 2) print '(A,I5,A,4F8.2)', ' VV10 response: vectors ', nt, '  s density/kernel/project/total ', &
   tt(2)-tt(1), tt(3)-tt(2), tt(4)-tt(3), tt(4)-tt(1)
end subroutine resp_batch

subroutine resp_add(nC, nocc, c, p1, p2, gt, X)
integer,intent(in) :: nC, nocc
type(rchunk_t),intent(in) :: c
real(4),intent(in) :: p1(ng), p2(ng), gt(ng,3)
real(8),intent(inout) :: X(nC,nocc)
real(4) :: T0(c%ng,nocc), HX(c%ns,c%ng), OL(c%ns,nocc), b1, b2, b3, e0
real(4) :: bk(c%ng,3)
integer :: k, m, i, j
do k = 1,c%ng
   j = c%i0 + k
   e0 = real(2.0d0*cw(j)*fs(j),4)
   b1 = p2(j)*real(gam(1,j),4) + e0*gt(j,1)
   b2 = p2(j)*real(gam(2,j),4) + e0*gt(j,2)
   b3 = p2(j)*real(gam(3,j),4) + e0*gt(j,3)
   bk(k,1) = b1 ; bk(k,2) = b2 ; bk(k,3) = b3
   do m = 1,c%ns
      HX(m,k) = b1*c%X1(m,k,1) + b2*c%X1(m,k,2) + b3*c%X1(m,k,3)
   enddo
enddo
do i = 1,nocc
   do k = 1,c%ng
      T0(k,i) = p1(c%i0+k)*c%Po(k,i) + bk(k,1)*c%dPo(k,i,1) + bk(k,2)*c%dPo(k,i,2) + bk(k,3)*c%dPo(k,i,3)
   enddo
enddo
call sgemm('N','N',c%ns,nocc,c%ng,1.0,c%X0,c%ns,T0,c%ng,0.0,OL,c%ns)
call sgemm('N','N',c%ns,nocc,c%ng,1.0,HX,c%ns,c%Po,c%ng,1.0,OL,c%ns)
do i = 1,nocc
   do m = 1,c%ns
      X(c%gidx(m),i) = X(c%gidx(m),i) + dble(OL(m,i))
   enddo
enddo
end subroutine resp_add

subroutine vv10h_timing(nC, P, nocc, Co)
integer,intent(in) :: nC, nocc
real(8),intent(in) :: P(nC,nC), Co(nC,nocc)
real(8),allocatable :: d2(:,:,:,:), Fy(:,:,:,:), L(:,:,:), Xt(:,:,:), X0(:,:,:), d0(:,:,:,:), F0(:,:,:,:)
real(8) :: t0, t1
integer :: nt, i, j, t
integer,parameter :: GR(6) = (/20,20,16,14,14,12/), GA(6) = (/86,50,110,86,50,50/)
nt = 3*natoms
allocate(d2(3,natoms,3,natoms), Fy(nC,nocc,3,natoms), L(nC,nocc,nt), Xt(nC,nocc,nt))
t0 = omp_get_wtime()
call vv10h_setup(nC, P, .false.)
t1 = omp_get_wtime()
print '(A,F8.2)', ' VV10 timing: setup ', t1-t0
Fy = 0.0d0
call vv10h_direct(nC, P, nocc, Co, d2, Fy)
print '(A,F8.2,A,ES20.12,A,ES20.12)', ' VV10 timing: direct ', omp_get_wtime()-t1, &
   '  sum|H| ', sum(abs(d2)), '  sum|dFC| ', sum(abs(Fy))
do t = 1,nt
   do j = 1,nocc
      do i = 1,nC
         L(i,j,t) = 0.05d0*sin(1.7d0*i + 0.9d0*j*j + 2.3d0*t)
      enddo
   enddo
enddo
Xt = 0.0d0
call vv10h_response(nC, nocc, Co, nt, L, Xt)
print '(A,ES20.12,A,ES20.12)', ' VV10 timing: response sum|X| ', sum(abs(Xt)), '  max ', maxval(abs(Xt))
Xt = 0.0d0
call vv10h_response(nC, nocc, Co, 8, L, Xt)
allocate(X0(nC,nocc,nt), d0(3,natoms,3,natoms), F0(nC,nocc,3,natoms))
Xt = 0.0d0
call vv10h_response(nC, nocc, Co, nt, L, Xt)
vv10h_tol_resp = 0.0d0 ; vv10h_tol_rhs = 0.0d0 ; vthr = 1.0d-9 ; vthr2 = 1.0d-12
X0 = 0.0d0
call vv10h_response(nC, nocc, Co, nt, L, X0)
F0 = 0.0d0
call vv10h_direct(nC, P, nocc, Co, d0, F0)
print '(6(A,ES9.2))', ' VV10 timing: low-rank error / max, response ', maxval(abs(Xt-X0)), '/', maxval(abs(X0)), &
   '  Hessian ', maxval(abs(d0-d2)), '/', maxval(abs(d0)), '  dF/dR C ', maxval(abs(F0-Fy)), '/', maxval(abs(F0))
vv10h_tol_resp = TOL_RESP ; vv10h_tol_rhs = TOL_RHS ; vthr = 1.0d-5 ; vthr2 = 1.0d-8
vv10h_tol_resp = TOL_RESP
do i = 1,6
   t1 = omp_get_wtime()
   call vv10h_setup(nC, P, .true., GR(i), GA(i))
   Xt = 0.0d0
   t0 = omp_get_wtime()
   call vv10h_response(nC, nocc, Co, nt, L, Xt)
   print '(A,2I5,A,I7,A,ES9.2,A,ES9.2,A,ES9.2,A,2F7.2)', ' VV10 timing: response grid ', GR(i), GA(i), ' points ', ng, &
      ' error ', maxval(abs(Xt-X0)), '/', maxval(abs(X0)), '  rms ratio ', sqrt(sum((Xt-X0)**2)/sum(X0**2)), &
      '  s setup/response ', t0-t1, omp_get_wtime()-t0
enddo
call vv10h_clear()
end subroutine vv10h_timing

subroutine vv10h_selftest(nC, P, nocc, Co)
integer,intent(in) :: nC, nocc
real(8),intent(in) :: P(nC,nC), Co(nC,nocc)
real(8),parameter :: h = 2.0d-3
real(8) :: cf(4), sh(4), E, e0, cd0, lam, dl(4)
real(8),allocatable :: g(:), g0(:), gn(:), H2(:,:), Hn(:,:), d2(:,:,:,:), Fy(:,:,:,:), F0(:,:), Fn(:,:)
real(8),allocatable :: PL(:,:), L(:,:,:), Xt(:,:,:)
real(8) :: er(5), mx(5), tl, t0
integer :: a, c, k, n3, y, i, j
n3 = 3*natoms
cf = (/ 1.0d0, -8.0d0, 8.0d0, -1.0d0 /)/12.0d0
sh = (/ -2.0d0, -1.0d0, 1.0d0, 2.0d0 /)
vv10h_rhocut = 1.0d-14 ; qrel = 0.0d0 ; vthr = 1.0d-9 ; vthr2 = 1.0d-13
vv10h_tol_resp = 0.0d0 ; vv10h_tol_rhs = 0.0d0
allocate(g(n3), g0(n3), gn(n3), H2(n3,n3), Hn(n3,n3), d2(3,natoms,3,natoms))
allocate(Fy(nC,nocc,3,natoms), F0(nC,nocc), Fn(nC,nocc))
call vv10h_setup(nC, P, .true.)
print '(A,I0,A,I0)', ' VV10 self-test: points ', ng, '  chunks ', nch
call vv10h_energy_gradient(nC, P, e0, g0, nocc, Co, F0)
t0 = omp_get_wtime()
Fy = 0.0d0
call vv10h_direct(nC, P, nocc, Co, d2, Fy)
print '(A,F18.12,A,F8.2)', ' VV10 self-test: energy ', e0, '  s Hessian ', omp_get_wtime()-t0
H2 = reshape(d2, (/n3,n3/))
er = 0.0d0 ; mx = 0.0d0
do a = 1,natoms
   do c = 1,3
      y = 3*(a-1) + c
      cd0 = atoms(a)%coor(c)
      gn(y) = 0.0d0 ; Hn(:,y) = 0.0d0 ; Fn = 0.0d0
      do k = 1,4
         atoms(a)%coor(c) = cd0 + sh(k)*h/ans2bohr
         call vv10h_setup(nC, P, .true.)
         call vv10h_energy_gradient(nC, P, E, g, nocc, Co, F0)
         gn(y) = gn(y) + cf(k)*E/h
         Hn(:,y) = Hn(:,y) + cf(k)*g/h
         Fn = Fn + cf(k)*F0/h
      enddo
      atoms(a)%coor(c) = cd0
      er(3) = max(er(3), maxval(abs(Fn - Fy(:,:,c,a)))) ; mx(3) = max(mx(3), maxval(abs(Fn)))
      print '(A,I4,I2,4(A,ES10.2))', ' VV10 self-test: atom', a, c, '  |dE|', abs(gn(y)-g0(y)), &
         '  |dH|', maxval(abs(Hn(:,y)-H2(:,y))), '  |dFC|', maxval(abs(Fn-Fy(:,:,c,a))), '  max|FC|', maxval(abs(Fn))
      flush(6)
   enddo
enddo
er(1) = maxval(abs(gn-g0)) ; mx(1) = maxval(abs(gn))
er(2) = maxval(abs(Hn-H2)) ; mx(2) = maxval(abs(Hn))
allocate(L(nC,nocc,1), Xt(nC,nocc,1), PL(nC,nC))
do j = 1,nocc
   do i = 1,nC
      L(i,j,1) = 0.05d0*sin(1.7d0*i + 0.9d0*j*j)
   enddo
enddo
PL = matmul(L(:,:,1), transpose(Co)) ; PL = PL + transpose(PL)
call vv10h_setup(nC, P, .true.)
Xt = 0.0d0
call vv10h_response(nC, nocc, Co, 1, L, Xt)
Fn = 0.0d0
lam = 1.0d-3
dl = sh*lam
do k = 1,4
   call vv10h_setup(nC, P + dl(k)*PL, .true.)
   call fock_c(nC, nocc, Co, F0)
   Fn = Fn + cf(k)*F0/lam
enddo
er(4) = maxval(abs(Fn - Xt(:,:,1))) ; mx(4) = maxval(abs(Fn))
print '(A,4(A,ES10.2,A,ES10.2))', ' VV10 self-test: max error / max value', '  gradient', er(1), ' /', mx(1), &
   '  Hessian', er(2), ' /', mx(2), '  dF/dR C', er(3), ' /', mx(3), '  response', er(4), ' /', mx(4)
vv10h_rhocut = -1.0d0 ; qrel = 1.0d-7 ; vthr = 1.0d-5 ; vthr2 = 1.0d-8
vv10h_tol_resp = TOL_RESP ; vv10h_tol_rhs = TOL_RHS
call vv10h_clear()
end subroutine vv10h_selftest

end module mod_vv10_hess

subroutine vv10h_response_ext(nC, nocc, Co, nt, L, Xt)
use mod_vv10_hess, only: vv10h_response
implicit none
integer,intent(in) :: nC, nocc, nt
real(8),intent(in) :: Co(nC,nocc), L(nC,nocc,nt)
real(8),intent(inout) :: Xt(nC,nocc,nt)
call vv10h_response(nC, nocc, Co, nt, L, Xt)
end subroutine vv10h_response_ext
